#!/usr/bin/env python3
"""General AST/regex detectors for slide-figure vs token-ledger parity,
plus 8 planted defective fixtures (CONTROL) and 8 clean fixtures (KNOWN_ANSWER).

Both live slide auditing (`scripts/audit_slide_figures.py`) and the 8+8 fixture
controls invoke the exact same `audit_figure_snippet()` function so no fixture
and no live slide can bypass or hardcode a separate code path.
"""

from __future__ import annotations

import argparse
import ast
import csv
from dataclasses import dataclass
from pathlib import Path
import re
from typing import Any


@dataclass(frozen=True)
class Finding:
    code: str
    lineno: int
    literal: str
    detail: str


_CORR_RE = re.compile(
    r"(?<![A-Za-z0-9_\\])(?:\\rho|rho|r)\s*=\s*\$?\s*([+-]?\d+\.\d+)"
)
_ZERO_LEAK_RE = re.compile(
    r"(?i)(?:\$?\b0(?:\.0+)?\$?\s*(?:bulk\s+)?leak\b)"
)
_MONOTONIC_RE = re.compile(r"(?i)\bmonotonic\b")
_CONE_RE = re.compile(
    r"(?i)(\d+(?:\.\d+)?)\s*(?:\\?\^\\circ|°|\s*deg(?:rees?)?)\$?\s*(?:dipole\s+)?cone"
)
_ACCEPT_PCT_RE = re.compile(
    r"(?i)\$?(\d+(?:\.\d+)?)\s*\\?%\$?\s*accept"
)
_PHI_SD_RE = re.compile(
    r"(?i)(?:\\phi|phi)\$?\s*SD\s*\$?(\d+(?:\.\d+)?)\s*(?:\\?\^\\circ|°|\s*deg(?:rees?)?)\$?"
)
_INTACT_TARGET_RE = re.compile(r"\b([A-Z][A-Z0-9]{2,})\s+intact\b")
_PLEA_RE = re.compile(r"(?i)\b(please\s+test|kindly\s+test|we\s+ask\s+you\s+to\s+test)\b")
_SDF_ASSIGN_RE = re.compile(
    r"([a-zA-Z0-9_]+_sdf)\s*=\s*[^\n]*(cry[12])_[^/\s\"']*_ITBM_(\d+)\.sdf"
)
_ITBM_ID_RE = re.compile(r"ITBM[_-](\d+)")
_NUM_RE = re.compile(r"[+-]?\d+(?:\.\d+)?")


def _parse_first_float(raw: str) -> float | None:
    m = _NUM_RE.search(str(raw))
    return float(m.group(0)) if m else None


def _approx_match(val: float, target: float, tol: float = 0.015) -> bool:
    return abs(val - target) <= tol


def _iter_str_constants(tree: ast.AST) -> list[tuple[int, str]]:
    """Return (lineno, text) for every literal string constant, ignoring f-string FormattedValues."""
    out: list[tuple[int, str]] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, str):
            text = node.value
            if text.strip():
                out.append((getattr(node, "lineno", 1), text))
    return out


def _refine_lineno(source_lines: list[str], start_ln: int, needle: str, line_offset: int) -> int:
    """Resolve the exact physical line inside an implicitly concatenated multi-line string."""
    probe = needle.strip().splitlines()[0]
    probe_key = probe.replace("$", "").strip()
    lo = max(0, start_ln - 1)
    hi = min(len(source_lines), start_ln + 20)
    for idx in range(lo, hi):
        if probe and probe in source_lines[idx]:
            return line_offset + idx
    if len(probe_key) >= 4:
        for idx in range(lo, hi):
            if probe_key in source_lines[idx].replace("$", ""):
                return line_offset + idx
    return line_offset + start_ln - 1


def _detect_hardcoded_bar_heights(
    tree: ast.AST, source_lines: list[str], line_offset: int
) -> list[Finding]:
    """Flag *.bar(x, [literal, ...]) calls with hardcoded numeric heights."""
    findings: list[Finding] = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        func = node.func
        if not (isinstance(func, ast.Attribute) and func.attr in ("bar", "barh")):
            continue
        if len(node.args) < 2:
            continue
        heights = node.args[1]
        if isinstance(heights, (ast.List, ast.Tuple)) and heights.elts:
            if all(
                isinstance(e, ast.Constant)
                and isinstance(e.value, (int, float))
                and not isinstance(e.value, bool)
                for e in heights.elts
            ):
                vals = [float(e.value) for e in heights.elts]  # type: ignore[union-attr]
                ln = getattr(node, "lineno", 1)
                raw_line = source_lines[ln - 1].strip() if 1 <= ln <= len(source_lines) else str(vals)
                findings.append(
                    Finding(
                        code="hardcoded_bar_heights",
                        lineno=line_offset + ln - 1,
                        literal=raw_line[:160],
                        detail=f"Hardcoded {func.attr}() heights {vals} instead of token/data array",
                    )
                )
    return findings


def _detect_correlation_mismatches(
    str_consts: list[tuple[int, str]],
    token_values: dict[str, str],
    bullet_text: str,
    line_offset: int,
) -> tuple[list[Finding], list[str]]:
    """Flag hardcoded r=/rho= string literals disagreeing with slide tokens."""
    findings: list[Finding] = []
    notes: list[str] = []

    corr_tokens: dict[str, float] = {}
    for key, raw in token_values.items():
        if key.startswith("snum:") or key.startswith("r2_2:"):
            continue
        if str(raw).startswith("R²"):
            continue
        val = _parse_first_float(raw)
        if val is not None and -1.0 <= val <= 1.0:
            corr_tokens[key] = val
            if ":" in key:
                corr_tokens.setdefault(key.split(":", 1)[1], val)

    # Identify tokens explicitly introduced as r = {{...}} or rho = {{...}} in blueprint prose.
    r_toks = re.findall(r"\br\s*=\s*\{\{([^}]+)\}\}", bullet_text)
    rho_toks = re.findall(r"\brho\s*=\s*\{\{([^}]+)\}\}", bullet_text)
    r_keys = [t.split(":", 1)[1] if ":" in t else t for t in r_toks]
    rho_keys = [t.split(":", 1)[1] if ":" in t else t for t in rho_toks]
    explicit_vals: list[float] = []
    for full_t, short_k in zip(r_toks + rho_toks, r_keys + rho_keys):
        if full_t in corr_tokens:
            explicit_vals.append(corr_tokens[full_t])
        elif short_k in corr_tokens:
            explicit_vals.append(corr_tokens[short_k])
    fallback_vals = list(corr_tokens.values())
    allowed_vals = explicit_vals if explicit_vals else fallback_vals

    # Also capture any est2 correlation tokens in the same bullet comparison ("from r = X dry to Y")
    to_toks = re.findall(r"\bdry\s+to\s+\{\{(est2:[^}]+)\}\}", bullet_text)
    for tt in to_toks:
        if tt in corr_tokens:
            allowed_vals.append(corr_tokens[tt])

    for ln, txt in str_consts:
        for m in _CORR_RE.finditer(txt):
            lit_val = float(m.group(1))
            sym_raw = m.group(0).split("=")[0].strip()
            if not allowed_vals:
                continue
            if not any(_approx_match(lit_val, tv, tol=0.011) for tv in allowed_vals):
                findings.append(
                    Finding(
                        code="correlation_mismatch",
                        lineno=line_offset + ln - 1,
                        literal=m.group(0).strip(),
                        detail=(
                            f"Hardcoded correlation {m.group(0).strip()} does not match "
                            f"slide correlation tokens {[round(v, 3) for v in allowed_vals]}"
                        ),
                    )
                )
            else:
                # Check minor symbol convention mismatch (r in blueprint vs rho in figure)
                if "rho" in sym_raw.lower() and r_keys and not rho_keys:
                    for k in r_keys:
                        if k in corr_tokens and _approx_match(lit_val, corr_tokens[k], tol=0.011):
                            notes.append(
                                f"L{line_offset + ln - 1}: figure writes {sym_raw}={lit_val:g} "
                                f"while blueprint writes r={{{k}}} ({corr_tokens[k]:g})"
                            )
    return findings, notes


def _detect_zero_leak_and_monotonic(
    str_consts: list[tuple[int, str]],
    token_values: dict[str, str],
    line_offset: int,
) -> list[Finding]:
    """Flag '0.00 leak'/'0 leak' when wall leak token > 0, and 'monotonic' when worst drop != 0."""
    findings: list[Finding] = []
    leak_tokens = {
        k: _parse_first_float(v)
        for k, v in token_values.items()
        if "WALL_LEAK" in k or ("LEAK" in k and "PERM" not in k)
    }
    leak_vals = [v for v in leak_tokens.values() if v is not None and v > 0.005]
    coup_drop_tokens = {
        k: _parse_first_float(v)
        for k, v in token_values.items()
        if "COUP_DROP" in k or "WORST_DROP" in k
    }
    drop_vals = [v for v in coup_drop_tokens.values() if v is not None and abs(v) > 0.005]

    for ln, txt in str_consts:
        if leak_vals:
            m = _ZERO_LEAK_RE.search(txt)
            if m:
                findings.append(
                    Finding(
                        code="zero_leak_claim",
                        lineno=line_offset + ln - 1,
                        literal=m.group(0).strip(),
                        detail=(
                            f"Figure asserts {m.group(0).strip()!r} while token ledger records "
                            f"non-zero wall leak {leak_tokens}"
                        ),
                    )
                )
        if drop_vals:
            m2 = _MONOTONIC_RE.search(txt)
            if m2 and "non-mono" not in txt.lower():
                findings.append(
                    Finding(
                        code="monotonic_claim",
                        lineno=line_offset + ln - 1,
                        literal=txt.strip().replace("\n", " ")[:120],
                        detail=(
                            f"Figure asserts 'monotonic' while token ledger records "
                            f"non-zero worst-step drop {coup_drop_tokens}"
                        ),
                    )
                )
    return findings


def _detect_cone_and_accept(
    str_consts: list[tuple[int, str]],
    source_lines: list[str],
    token_values: dict[str, str],
    all_deck_tokens: dict[str, dict[str, str]],
    line_offset: int,
) -> list[Finding]:
    """Flag dipole-cone angle mismatches (own or cross-slide) and untokenized acceptance % literals."""
    findings: list[Finding] = []
    cone_tokens: dict[str, float] = {}
    accept_tokens: dict[str, float] = {}

    sources = [("<own>", token_values), *sorted(all_deck_tokens.items())]
    for sid, tmap in sources:
        for k, v in tmap.items():
            fv = _parse_first_float(v)
            if fv is None:
                continue
            if "CONE" in k.upper():
                cone_tokens.setdefault(f"{sid}:{k}", fv)
            if any(tok in k.upper() for tok in ("SCREENED_MEAN", "CAVITY_MEAN", "ACCEPT")):
                accept_tokens.setdefault(f"{sid}:{k}", fv)

    for ln, txt in str_consts:
        for m in _CONE_RE.finditer(txt):
            angle = float(m.group(1))
            if cone_tokens and not any(_approx_match(angle, cv, tol=0.5) for cv in cone_tokens.values()):
                exact_ln = _refine_lineno(source_lines, ln, m.group(0), line_offset)
                findings.append(
                    Finding(
                        code="cone_angle_mismatch",
                        lineno=exact_ln,
                        literal=m.group(0).strip(),
                        detail=(
                            f"Figure hardcodes {angle:g} deg cone vs deck token(s) {cone_tokens}"
                        ),
                    )
                )
        for m in _ACCEPT_PCT_RE.finditer(txt):
            pct = float(m.group(1))
            if accept_tokens and not any(_approx_match(pct, av, tol=0.002) for av in accept_tokens.values()):
                exact_ln = _refine_lineno(source_lines, ln, m.group(0), line_offset)
                findings.append(
                    Finding(
                        code="untokenized_acceptance_pct",
                        lineno=exact_ln,
                        literal=m.group(0).strip(),
                        detail=(
                            f"Figure hardcodes acceptance {pct:g}% not matching tokenized "
                            f"acceptance values {accept_tokens}"
                        ),
                    )
                )
    return findings


def _detect_phi_sd_mismatch(
    str_consts: list[tuple[int, str]],
    token_values: dict[str, str],
    line_offset: int,
) -> list[Finding]:
    """Flag hardcoded backbone phi SD values disagreeing with *PHI_SD* token."""
    findings: list[Finding] = []
    sd_tokens = {
        k: _parse_first_float(v)
        for k, v in token_values.items()
        if "PHI_SD" in k.upper()
    }
    sd_vals = [v for v in sd_tokens.values() if v is not None]
    if not sd_vals:
        return findings
    for ln, txt in str_consts:
        for m in _PHI_SD_RE.finditer(txt):
            val = float(m.group(1))
            if not any(_approx_match(val, tv, tol=0.05) for tv in sd_vals):
                findings.append(
                    Finding(
                        code="sd_mismatch",
                        lineno=line_offset + ln - 1,
                        literal=m.group(0).strip(),
                        detail=f"Figure hardcodes phi SD {val:g} deg vs token {sd_tokens}",
                    )
                )
    return findings


def _detect_label_contradiction_and_clip(
    tree: ast.AST,
    str_consts: list[tuple[int, str]],
    token_values: dict[str, str],
    bullet_text: str,
    line_offset: int,
) -> list[Finding]:
    """Flag '<TARGET> intact' when token/blueprint show worsening, and right-edge text clipping risk."""
    findings: list[Finding] = []
    xlim_by_ax: dict[str, tuple[float, float]] = {}
    for node in ast.walk(tree):
        if (
            isinstance(node, ast.Call)
            and isinstance(node.func, ast.Attribute)
            and node.func.attr == "set_xlim"
            and isinstance(node.func.value, ast.Name)
            and len(node.args) >= 2
        ):
            lo = node.args[0].value if isinstance(node.args[0], ast.Constant) and isinstance(node.args[0].value, (int, float)) else None
            hi = node.args[1].value if isinstance(node.args[1], ast.Constant) and isinstance(node.args[1].value, (int, float)) else None
            if lo is not None and hi is not None:
                xlim_by_ax[node.func.value.id] = (float(lo), float(hi))

    for ln, txt in str_consts:
        for m in _INTACT_TARGET_RE.finditer(txt):
            tgt = m.group(1)
            dry_k = f"{tgt}_DRY_RMSE"
            fep_k = f"{tgt}_FEP_RMSE"
            dry_v = _parse_first_float(token_values[dry_k]) if dry_k in token_values else None
            fep_v = _parse_first_float(token_values[fep_k]) if fep_k in token_values else None
            worsens = bool(re.search(rf"(?i)\b{re.escape(tgt)}\b[^.]*\bworsen", bullet_text))
            if worsens or (dry_v is not None and fep_v is not None and fep_v > dry_v):
                findings.append(
                    Finding(
                        code="target_label_contradiction",
                        lineno=line_offset + ln - 1,
                        literal=m.group(0),
                        detail=(
                            f"Figure labels '{m.group(0)}' while blueprint/tokens report {tgt} "
                            f"worsens ({dry_k}={dry_v}, {fep_k}={fep_v})"
                        ),
                    )
                )

    for node in ast.walk(tree):
        if (
            isinstance(node, ast.Call)
            and isinstance(node.func, ast.Attribute)
            and node.func.attr == "text"
            and isinstance(node.func.value, ast.Name)
            and node.func.value.id in xlim_by_ax
            and len(node.args) >= 3
        ):
            ax_name = node.func.value.id
            x_node, _, s_node = node.args[:3]
            if (
                isinstance(x_node, ast.Constant)
                and isinstance(x_node.value, (int, float))
                and isinstance(s_node, ast.Constant)
                and isinstance(s_node.value, str)
            ):
                lo, hi = xlim_by_ax[ax_name]
                span = hi - lo
                ha_right = any(
                    kw.arg == "ha"
                    and isinstance(kw.value, ast.Constant)
                    and kw.value.value == "right"
                    for kw in node.keywords
                )
                if span > 0 and not ha_right and (hi - float(x_node.value)) / span < 0.30:
                    if len(s_node.value) >= 10:
                        ln = getattr(node, "lineno", 1)
                        findings.append(
                            Finding(
                                code="clipped_label_risk",
                                lineno=line_offset + ln - 1,
                                literal=s_node.value[:80],
                                detail=(
                                    f"Left-aligned text at x={x_node.value} sits within "
                                    f"{100*(hi-float(x_node.value))/span:.1f}% of xlim upper edge {hi}"
                                ),
                            )
                        )
    return findings


def _detect_isoform_rows_and_plea(
    tree: ast.AST,
    sdf_isoform_map: dict[str, tuple[str, int, str]],
    blueprint_conclusion: str,
    line_offset: int,
    blueprint_conclusion_line: int = 0,
) -> list[Finding]:
    """Flag CRY1/CRY2 card row swaps, missing rendered CRY2 compound cards, and non-neutral plea text."""
    findings: list[Finding] = []
    if not sdf_isoform_map and not _PLEA_RE.search(blueprint_conclusion):
        return findings

    row_compounds: dict[str, list[tuple[int, str]]] = {}
    panel_rendered_cids: set[str] = set()

    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            tname = node.targets[0].id
            if tname in ("row1", "row2") and isinstance(node.value, ast.List):
                entries: list[tuple[int, str]] = []
                for elt in node.value.elts:
                    if isinstance(elt, ast.Tuple):
                        for item in elt.elts:
                            if isinstance(item, ast.Constant) and isinstance(item.value, str):
                                m = _ITBM_ID_RE.search(item.value)
                                if m:
                                    entries.append((getattr(item, "lineno", 1), m.group(1)))
                                    break
                row_compounds[tname] = entries
        if isinstance(node, ast.Constant) and isinstance(node.value, str):
            m = _ITBM_ID_RE.search(node.value)
            if m and ("s20_cry2" in node.value or "7V8Z" in node.value):
                panel_rendered_cids.add(m.group(1))
        if isinstance(node, ast.Tuple):
            strs = [
                elt.value
                for elt in node.elts
                if isinstance(elt, ast.Constant) and isinstance(elt.value, str)
            ]
            if any("s20_cry2" in s for s in strs):
                for s in strs:
                    m = _ITBM_ID_RE.search(s)
                    if m:
                        panel_rendered_cids.add(m.group(1))

    # Check row1 (CRY1) and row2 (CRY2) against SDF assignment isoform
    expected_iso_by_row = {"row1": "cry1", "row2": "cry2"}
    for rname, entries in sorted(row_compounds.items()):
        exp_iso = expected_iso_by_row[rname]
        for ln, cid in entries:
            if cid in sdf_isoform_map:
                actual_iso, sdf_ln, sdf_lit = sdf_isoform_map[cid]
                if actual_iso != exp_iso:
                    findings.append(
                        Finding(
                            code="isoform_row_mismatch",
                            lineno=line_offset + ln - 1,
                            literal=f"{rname}: ITBM_{cid} vs L{sdf_ln} {sdf_lit}",
                            detail=(
                                f"ITBM-{cid} SDF is assigned to {actual_iso.upper()} (L{sdf_ln}) "
                                f"but placed in {rname} ({exp_iso.upper()} row)"
                            ),
                        )
                    )

    if "row2" in row_compounds:
        row2_cids = {cid for _, cid in row_compounds["row2"]}
        for cid in sorted(panel_rendered_cids):
            if cid in sdf_isoform_map and sdf_isoform_map[cid][0] == "cry2" and cid not in row2_cids:
                sdf_ln, sdf_lit = sdf_isoform_map[cid][1], sdf_isoform_map[cid][2]
                findings.append(
                    Finding(
                        code="missing_panel_d_card",
                        lineno=sdf_ln,
                        literal=f"ITBM-{cid} ({sdf_lit})",
                        detail=(
                            f"CRY2 compound ITBM-{cid} is rendered in 3D panel but absent from panel d row2"
                        ),
                    )
                )

    m_plea = _PLEA_RE.search(blueprint_conclusion)
    if m_plea:
        findings.append(
            Finding(
                code="non_neutral_prose",
                lineno=blueprint_conclusion_line,
                literal=m_plea.group(0),
                detail=f"Blueprint conclusion contains non-neutral plea phrasing: {m_plea.group(0)!r}",
            )
        )
    return findings


def _detect_occ_mean_mismatch(
    token_values: dict[str, str],
    computed_bar_means: dict[str, float] | None,
    line_offset: int,
    source_lines: list[str],
) -> list[Finding]:
    """Flag *OCC_MEAN* token disagreeing with actual plotted CRY1/CRY2 refill bar heights."""
    findings: list[Finding] = []
    if not computed_bar_means:
        return findings
    occ_tokens = {
        k: _parse_first_float(v)
        for k, v in token_values.items()
        if "CRY1_OCC_MEAN" in k.upper()
    }
    if not occ_tokens:
        return findings
    bar_vals = [v for k, v in computed_bar_means.items() if "cry1" in k.lower()]
    if not bar_vals:
        return findings
    bar_ln = 1
    for i, ln in enumerate(source_lines, 1):
        if "c1_spo_occ" in ln or "bar(" in ln:
            bar_ln = i
            break
    for k, tok_v in occ_tokens.items():
        if tok_v is not None and not any(_approx_match(tok_v, bv, tol=0.025) for bv in bar_vals):
            formatted = {bk: round(bv, 4) for bk, bv in sorted(computed_bar_means.items()) if "cry1" in bk.lower()}
            findings.append(
                Finding(
                    code="occupancy_mean_mismatch",
                    lineno=line_offset + bar_ln - 1,
                    literal=f"{k}={tok_v:.2f} vs bars {formatted}",
                    detail=(
                        f"Blueprint/token {k}={tok_v:.2f} disagrees with plotted CRY1 "
                        f"occupancy bars {formatted}"
                    ),
                )
            )
    return findings


def extract_sdf_isoform_map(full_source: str) -> dict[str, tuple[str, int, str]]:
    """Map ITBM numeric ID -> (cry1|cry2, 1-based line number, filename literal)."""
    mapping: dict[str, tuple[str, int, str]] = {}
    for lineno, line in enumerate(full_source.splitlines(), 1):
        m = _SDF_ASSIGN_RE.search(line)
        if m:
            iso, cid = m.group(2).lower(), m.group(3)
            fname = line.split('"')[-2] if '"' in line else m.group(0)
            mapping[cid] = (iso, lineno, Path(fname).name)
    return mapping


def audit_figure_snippet(
    source: str,
    *,
    token_values: dict[str, str] | None = None,
    all_deck_tokens: dict[str, dict[str, str]] | None = None,
    bullet_text: str = "",
    blueprint_conclusion: str = "",
    blueprint_conclusion_line: int = 0,
    sdf_isoform_map: dict[str, tuple[str, int, str]] | None = None,
    computed_bar_means: dict[str, float] | None = None,
    line_offset: int = 1,
) -> tuple[list[Finding], list[str]]:
    """Run all general figure-vs-token parity checks on one Python snippet or function body."""
    tok_map = token_values or {}
    deck_map = all_deck_tokens or {}
    source_lines = source.splitlines()
    tree = ast.parse(source)
    str_consts = _iter_str_constants(tree)

    findings: list[Finding] = []
    notes: list[str] = []

    findings.extend(_detect_hardcoded_bar_heights(tree, source_lines, line_offset))
    corr_f, corr_notes = _detect_correlation_mismatches(str_consts, tok_map, bullet_text, line_offset)
    findings.extend(corr_f)
    notes.extend(corr_notes)
    findings.extend(_detect_zero_leak_and_monotonic(str_consts, tok_map, line_offset))
    findings.extend(_detect_cone_and_accept(str_consts, source_lines, tok_map, deck_map, line_offset))
    findings.extend(_detect_phi_sd_mismatch(str_consts, tok_map, line_offset))
    findings.extend(_detect_label_contradiction_and_clip(tree, str_consts, tok_map, bullet_text, line_offset))
    findings.extend(
        _detect_isoform_rows_and_plea(
            tree,
            sdf_isoform_map or {},
            blueprint_conclusion,
            line_offset,
            blueprint_conclusion_line=blueprint_conclusion_line,
        )
    )
    findings.extend(_detect_occ_mean_mismatch(tok_map, computed_bar_means, line_offset, source_lines))

    return findings, notes


def build_planted_bad_fixtures() -> list[dict[str, Any]]:
    return [
        {
            "fixture_id": "bad_01_hardcoded_bar_heights",
            "defect_class": "hardcoded_bar_heights",
            "source": 'ax_a.bar([0, 1], [0.45, 0.80], width=0.52)\n',
            "token_values": {"HSP_STD1": "0.46", "HSP_P1": "0.91"},
        },
        {
            "fixture_id": "bad_02_corr_literal_mismatch",
            "defect_class": "correlation_mismatch",
            "source": 'ax_a.scatter(x, y, label=r"UMA ($r=0.81$)")\n',
            "token_values": {"BM_PLA_UMA": "0.95"},
            "bullet_text": "Energies agree (r = {{est2:BM_PLA_UMA}}).",
        },
        {
            "fixture_id": "bad_03_zero_leak_contradiction",
            "defect_class": "zero_leak_claim",
            "source": 'ax.text(0.39, 0.37, "4.29 A wall: 0.00 bulk leak")\n',
            "token_values": {"DLI_WALL_LEAK": "0.12"},
        },
        {
            "fixture_id": "bad_04_monotonic_contradiction",
            "defect_class": "monotonic_claim",
            "source": 'ax_e.plot(b, n, label=r"Coupled wall + MD ($0$ leak, monotonic)")\n',
            "token_values": {"DLI_WALL_LEAK": "0.12", "DLI_COUP_DROP": "-0.10"},
        },
        {
            "fixture_id": "bad_05_cone_angle_mismatch",
            "defect_class": "cone_angle_mismatch",
            "source": 'ax_c.text(0.5, 0.4, r"Screened $52^\\circ$ dipole cone")\n',
            "all_deck_tokens": {"s09": {"CD_CONE_DEG": "35 deg"}},
        },
        {
            "fixture_id": "bad_06_phi_sd_mismatch",
            "defect_class": "sd_mismatch",
            "source": 'ax_a.text(-93.0, -3.5, r"Locked ($\\phi$ SD $3.2^\\circ$)")\n',
            "token_values": {"TRP_PHI_SD": "4.65 deg"},
        },
        {
            "fixture_id": "bad_07_rho_literal_mismatch",
            "defect_class": "correlation_mismatch",
            "source": 'ax_c.text(0.97, 0.06, r"$0/8$ published; flat $\\rho=-0.17$")\n',
            "token_values": {"TRP_LORO_RHO": "-0.07"},
            "bullet_text": "Local energy stays flat (r = {{est2:TRP_LORO_RHO}}).",
        },
        {
            "fixture_id": "bad_08_isoform_row_swap_and_plea",
            "defect_class": "isoform_row_mismatch",
            "source": 'row2 = [(None, "ITBM_14823", "MD", "explicit", "#009E73")]\n',
            "sdf_isoform_map": {"14823": ("cry1", 516, "champ_03_cry1_7dli_ITBM_14823.sdf")},
            "blueprint_conclusion": "Nomination complete, and please test these.",
        },
    ]


def build_clean_fixtures() -> list[dict[str, Any]]:
    return [
        {
            "fixture_id": "clean_01_dynamic_bar_heights",
            "fixture_class": "dynamic_bars",
            "source": 'vals = [float(t["a"]), float(t["b"])]\nax_a.bar([0, 1], vals, width=0.52)\n',
            "token_values": {"HSP_STD1": "0.46", "HSP_P1": "0.91"},
        },
        {
            "fixture_id": "clean_02_fstring_corr_label",
            "fixture_class": "fstring_corr",
            "source": 'ax_a.plot(x, y, label=rf"Model ($r={r_val:.2f}$)")\n',
            "token_values": {"BM_PLA_UMA": "0.95"},
            "bullet_text": "Energies agree (r = {{est2:BM_PLA_UMA}}).",
        },
        {
            "fixture_id": "clean_03_matching_corr_literal",
            "fixture_class": "matching_corr",
            "source": 'ax_b.scatter(x, y, label=r"Persistent ($r=-0.55$)")\n',
            "token_values": {"EV71_UMA_BFAC": "-0.55"},
            "bullet_text": "Water energies track B-factors (r = {{est2:EV71_UMA_BFAC}}).",
        },
        {
            "fixture_id": "clean_04_nonzero_leak_fstring",
            "fixture_class": "dynamic_leak",
            "source": 'ax.text(0.39, 0.37, f"4.29 A wall: {leak_val:.2f} leak")\n',
            "token_values": {"DLI_WALL_LEAK": "0.12", "DLI_COUP_DROP": "-0.10"},
        },
        {
            "fixture_id": "clean_05_matching_cone_deg",
            "fixture_class": "matching_cone",
            "source": 'ax_c.text(0.5, 0.4, r"Screened $35^\\circ$ dipole cone")\n',
            "all_deck_tokens": {"s09": {"CD_CONE_DEG": "35 deg"}},
        },
        {
            "fixture_id": "clean_06_matching_phi_sd",
            "fixture_class": "matching_sd",
            "source": 'ax_a.text(-93.0, -3.5, r"Locked ($\\phi$ SD $4.65^\\circ$)")\n',
            "token_values": {"TRP_PHI_SD": "4.65 deg"},
        },
        {
            "fixture_id": "clean_07_matching_isoform_rows",
            "fixture_class": "matching_isoform",
            "source": (
                'row1 = [(None, "ITBM_14823", "CRY1 MD", "explicit", "#009E73")]\n'
                'row2 = [(None, "ITBM_00155", "CRY2 MD", "explicit", "#7C3AED")]\n'
            ),
            "sdf_isoform_map": {
                "14823": ("cry1", 516, "champ_03_cry1_7dli_ITBM_14823.sdf"),
                "00155": ("cry2", 517, "champ_02_cry2_7v8z_ITBM_00155.sdf"),
            },
            "blueprint_conclusion": "Orthogonal screening nominates reproducible modulators.",
        },
        {
            "fixture_id": "clean_08_matching_occ_bar",
            "fixture_class": "matching_occ",
            "source": 'ax_c.bar(xc, [c1_spo_occ, c2_spo_occ])\n',
            "token_values": {"E4_CRY1_OCC_MEAN": "0.94"},
            "computed_bar_means": {"cry1_spo_mean": 0.9409, "cry1_dry_mean": 0.8759},
        },
    ]


def _write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def run_fixtures(out_bad: Path, out_clean: Path) -> tuple[int, int]:
    bad_rows: list[dict[str, Any]] = []
    for fx in build_planted_bad_fixtures():
        findings, _ = audit_figure_snippet(
            fx["source"],
            token_values=fx.get("token_values"),
            all_deck_tokens=fx.get("all_deck_tokens"),
            bullet_text=fx.get("bullet_text", ""),
            blueprint_conclusion=fx.get("blueprint_conclusion", ""),
            sdf_isoform_map=fx.get("sdf_isoform_map"),
            computed_bar_means=fx.get("computed_bar_means"),
        )
        codes = ";".join(sorted({f.code for f in findings})) or "none"
        bad_rows.append({
            "fixture_id": fx["fixture_id"],
            "defect_class": fx["defect_class"],
            "n_findings": len(findings),
            "finding_codes": codes,
            "falsely_accepted": 1 if len(findings) == 0 else 0,
        })

    clean_rows: list[dict[str, Any]] = []
    for fx in build_clean_fixtures():
        findings, _ = audit_figure_snippet(
            fx["source"],
            token_values=fx.get("token_values"),
            all_deck_tokens=fx.get("all_deck_tokens"),
            bullet_text=fx.get("bullet_text", ""),
            blueprint_conclusion=fx.get("blueprint_conclusion", ""),
            sdf_isoform_map=fx.get("sdf_isoform_map"),
            computed_bar_means=fx.get("computed_bar_means"),
        )
        codes = ";".join(sorted({f.code for f in findings})) or "none"
        clean_rows.append({
            "fixture_id": fx["fixture_id"],
            "fixture_class": fx["fixture_class"],
            "n_findings": len(findings),
            "finding_codes": codes,
            "accepted_ok": 1 if len(findings) == 0 else 0,
        })

    _write_csv(
        out_bad,
        ["fixture_id", "defect_class", "n_findings", "finding_codes", "falsely_accepted"],
        bad_rows,
    )
    _write_csv(
        out_clean,
        ["fixture_id", "fixture_class", "n_findings", "finding_codes", "accepted_ok"],
        clean_rows,
    )
    n_bad_caught = sum(1 for r in bad_rows if r["falsely_accepted"] == 0)
    n_clean_ok = sum(1 for r in clean_rows if r["accepted_ok"] == 1)
    return n_bad_caught, n_clean_ok


def main() -> int:
    parser = argparse.ArgumentParser(description="Evaluate 8 planted bad and 8 clean figure-token fixtures.")
    parser.add_argument("--out-bad", type=Path, default=Path("data/planted_fig_drift_8.csv"))
    parser.add_argument("--out-clean", type=Path, default=Path("data/clean_fig_fixtures_8.csv"))
    args = parser.parse_args()
    n_bad_caught, n_clean_ok = run_fixtures(args.out_bad, args.out_clean)
    print(f"[check_fig_tokens] planted_bad caught={n_bad_caught}/8, clean accepted={n_clean_ok}/8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
