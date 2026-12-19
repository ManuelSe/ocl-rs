---
name: review-scientific-code
description: Use for review scientific code tasks. Reproduce independently, check inputs and assumptions, inspect tolerances and changes to references, challenge edge cases and report blocking findings with evidence.
---
Start with the requested component and a clean pin via `python3 scripts/project.py doctor`.
Run `python3 scripts/project.py verify` and inspect its evidence.
Reproduce independently, check inputs and assumptions, inspect tolerances and changes to references, challenge edge cases and report blocking findings with evidence.

Example — On a fresh checkout independently derive benzene counts from validation/scientific. Record scope, hashes, date and findings in docs/decisions.md.
Negative check — block unexplained drift or self-approval. Stop and report failures in docs/handoff.md.
Finish only with linked evidence and explicit gaps.
