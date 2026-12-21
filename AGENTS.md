# Working on OCL-RS

## Start every task

Read docs/project-brief.md, docs/decisions.md and docs/handoff.md. Run
python3 scripts/project.py status and inspect the working tree. Select a ready
component with satisfied dependencies and read its upstream mappings and tests.
Use the matching .agents/skills workflow. Preserve other work and keep scope narrow.

## Phase boundary

Java Reference Validation 1.0 is a prerequisite for Rust implementation.
A passing Bootstrap pilot cannot open the gate. If the gate is closed, work on
the Java suite, coverage gaps, contracts, data or infrastructure. Never edit a
status flag to bypass missing evidence.

## Scientific integrity

- Treat upstream/openchemlib as read-only. Verify the pinned SHA and resources.
- Read the relevant source, call sites, defaults and mutation side effects first.
- Keep Java observations, independent expectations and candidate outputs separate.
- Never generate an expected result from the implementation under test.
- Do not weaken tolerances, drop cases, change scientific defaults or rewrite
  accepted outputs to resolve failures. Submit evidence changes separately.
- Preserve atom mappings, charge, isotopes, query and stereo features, units,
  numerical order and bit semantics. Investigate every unexplained discrepancy.
- Reduce discrepancies to reproductions and retain regression tests. Record
  known upstream bugs with impacted versions, evidence and review status.
- Keep the official algorithm path stable. Give new science separate identities,
  tests, versions and provenance.

## Engineering

- For upstream PR drafts, use natural passive prose and Markdown. Include a
  minimal fenced Java example wherever practical. Run it on the unchanged
  parent and the isolated fix, and state the observed and expected results.
  If a short example would hide required setup, give precise reproduction
  steps. Preserve approved revisions.

- Preserve class names and map public methods to predictable snake_case.
  Document overloads, inheritance, nulls, errors, defaults and convenience aliases.
- Keep core chemistry independent of Python and MCP. Design scalar and batch
  semantics together. Preserve input IDs and order under parallel execution.
- Prefer safe Rust. Require documented invariants and targeted review for unsafe
  code. Validate equivalence before optimizing. Benchmark against warmed Java.
- Run python3 scripts/project.py verify and the relevant component checks.
  Record commands, case counts, failures, skipped checks and actual evidence.
- Work in an assigned branch and worktree if parallelized. Coordinate ownership
  of shared schemas, dependencies, manifests and reference data.
- Do not expose private molecules, credentials or local paths in logs or uploads.
  Do not publish, push, open external issues or change remote settings unless
  authorized by the user.

## Finish

Update component evidence, coverage, API mappings, decisions and the handoff.
Describe changes, deviations, checks and remaining risks. Distinguish untested,
blocked, expected upstream failures and passing results. Never certify your own
scientific exceptions as independently reviewed.
