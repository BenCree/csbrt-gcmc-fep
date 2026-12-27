# Multi-Agent Research Instructions

This project follows Anthropic's orchestrator-worker research workflow
(https://www.anthropic.com/research/multi-agent-research-system) with `claimcheck`
as the impartial statistical referee.

## Orchestrator-Worker Loop

1. **LeadResearcher (Plan & Persist):**
   - Inspect available tools and schema first (`claimcheck_get_schema`, `claimcheck_get_context`).
   - Use extended thinking to decompose the question, pick an effort tier (`simple`,
     `comparison`, or `complex`), and persist the plan to `research/plan.md` before delegating.
2. **Parallel Subagents (Explore & Write Artifacts):**
   - Spawn `3-5` subagents in parallel per wave for breadth-first tasks (never sequentially when
     independent), and invoke `3+` independent tool calls in parallel inside each subagent.
   - Give every subagent all four brief fields in `research/subagents.jsonl` (via
     `claimcheck_log_subagent`): `objective`, `output_format`, `tools_and_sources`, and
     `task_boundaries` (`owned_paths`, `excluded_paths`, `max_tool_calls`).
   - **Start wide, then narrow down:** begin with short, broad queries to map the landscape,
     evaluate results with interleaved thinking, and progressively narrow focus.
   - **Prefer primary sources** (peer-reviewed papers, raw data, official docs, source code)
     over SEO summaries or secondary blogs.
   - **Direct filesystem handoff:** write structured outputs (CSV tables, scripts, figures)
     directly to owned paths under `data/` and return lightweight references to avoid the
     "game of telephone".
3. **CitationAgent & End-State Verification:**
   - Attach primary-source attribution (`evidence.source`, `evidence.locator`, `extracted_by`)
     to every `[[relationships]]` claim and include both `_CONTROL` and `_KNOWN_ANSWER` claims.
   - Pre-register claims in `context.toml` before judging results; never compute ad-hoc verdicts
     outside `claimcheck`.
   - Evaluate end-state checkpoints rather than rigid step counts:
     - `python -m claimcheck.validate . --check`
     - `snakemake -n && snakemake -c1`
     - `python -m claimcheck.scrutiny .`
     - `python -m claimcheck.grading .`
     - `python check_bestpractices.py --paper multi_agent_research --root . --severity must`
