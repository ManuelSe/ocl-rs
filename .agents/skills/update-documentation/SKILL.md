---
name: update-documentation
description: Use for update documentation tasks. Regenerate API and coverage tables, validate links and examples, update decisions, provenance and handoff. Keep planned capabilities visibly distinct.
---
Start with the requested component and a clean pin via `python3 scripts/project.py doctor`.
Run `python3 scripts/project.py inventory` and inspect its evidence.
Regenerate API and coverage tables, validate links and examples, update decisions, provenance and handoff. Keep planned capabilities visibly distinct.

Example — Reconcile docs/api.md and inventory/coverage.md against getAtoms overloads, run verify and follow README.md examples. Record gaps in docs/handoff.md.
Negative check — reject orphan links and untested parity claims. Stop and report failures in docs/handoff.md.
Finish only with linked evidence and explicit gaps.
