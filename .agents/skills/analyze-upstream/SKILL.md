---
name: analyze-upstream
description: Use for analyze upstream tasks. Verify pin, inspect declarations, call sites, cached state, resources and dependency cycles. Produce a component dossier with source links, edge cases and unresolved questions.
---
Start with the requested component and a clean pin via `python3 scripts/project.py doctor`.
Run `python3 scripts/project.py inventory` and inspect its evidence.
Verify pin, inspect declarations, call sites, cached state, resources and dependency cycles. Produce a component dossier with source links, edge cases and unresolved questions.

Example — Trace SmilesParser.parseMolecule through helper initialization and Canonizer in upstream/openchemlib. Join inventory/components.json to inventory/generated.json by source. Record cyclic dependencies and null behaviour in docs/pilot.md.
Negative check — reject unresolved source IDs. Stop and report failures in docs/handoff.md.
Finish only with linked evidence and explicit gaps.
