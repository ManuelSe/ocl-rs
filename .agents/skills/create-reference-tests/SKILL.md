---
name: create-reference-tests
description: Use for create reference tests tasks. Derive shared cases, JUnit tests, independent expectations and controls. Run on the pin twice, label provenance and submit candidate observations separately.
---
Start with the requested component and a clean pin via `python3 scripts/project.py doctor`.
Run `python3 scripts/project.py reference-candidate` and inspect its evidence.
Derive shared cases, JUnit tests, independent expectations and controls. Run on the pin twice, label provenance and submit candidate observations separately.

Example — For benzene derive six aromatic bonds before inspecting observations. Add validation/specs and validation/scientific cases, run test-java and verify, diff both captures under reports/local against validation/reference.
Negative check — change six to five on a temporary copy and require failure. Stop and report failures in docs/handoff.md.
Finish only with linked evidence and explicit gaps.
