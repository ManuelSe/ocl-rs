---
name: investigate-discrepancy
description: Use for investigate discrepancy tasks. Reproduce on a clean pin, isolate stage, shrink structure or operation sequence with chemistry intact, classify root cause and add a regression.
---
Start with the requested component and a clean pin via `python3 scripts/project.py doctor`.
Run `python3 scripts/project.py test-java` and inspect its evidence.
Reproduce on a clean pin, isolate stage, shrink structure or operation sequence with chemistry intact, classify root cause and add a regression.

Example — For stereo collapse compare parse, parity and encoding separately. Preserve chiral neighbours while shrinking and save input plus cause under validation/regression.
Negative check — swap enantiomers and require the keyed baseline comparison to fail. Stop and report failures in docs/handoff.md.
Finish only with linked evidence and explicit gaps.
