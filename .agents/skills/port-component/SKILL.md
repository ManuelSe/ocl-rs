---
name: port-component
description: Use for port component tasks. Verify both gates and source map. Write a behaviour contract, port one bounded component and link tests. Stop on missing reference coverage or ambiguous behaviour.
---
Start with the requested component and a clean pin via `python3 scripts/project.py doctor`. Stop before implementation unless Java 1.0 and component evidence both pass.
Run `python3 scripts/project.py port-component` and inspect its evidence.
Verify both gates and source map. Write a behaviour contract, port one bounded component and link tests. Stop on missing reference coverage or ambiguous behaviour.

Example — After global and component review, map getAtoms to get_atoms in docs/api.md and test against hydrogen permutations from validation/java before integrating.
Negative check — closed status must return nonzero from port-component. Stop and report failures in docs/handoff.md.
Finish only with linked evidence and explicit gaps.
