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

When drafting an upstream PR, follow the repository rule in AGENTS.md.
Prefer a small fenced Java example that exercises the public API. Compile
and run the exact excerpt with the same setup against the unmodified
parent and the isolated fix. Verify that the result distinguishes the
two builds and that the companion control still passes. Compare the
rendered snippet with the tested text before review. For cases requiring
external files, concurrency or other setup that cannot be shown faithfully
in a snippet, describe reproducible steps and the required inputs.
