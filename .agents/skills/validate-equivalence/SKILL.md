---
name: validate-equivalence
description: Use for validate equivalence tasks. Compare complete keyed results, exact fields, mapped structures, numerical errors and stochastic evidence. Report missing, extra and duplicate cases and reduced failures.
---
Start with the requested component and a clean pin via `python3 scripts/project.py doctor`.
Run `python3 scripts/project.py verify` and inspect its evidence.
Compare complete keyed results, exact fields, mapped structures, numerical errors and stochastic evidence. Report missing, extra and duplicate cases and reduced failures.

Example — Use validation/differential for two captures of benzene. Align atom indices before checking labels. Review numerical margins and seeds in docs/validation.md.
Negative check — delete a result in scratch space and require rejection. Stop and report failures in docs/handoff.md.
Finish only with linked evidence and explicit gaps.
