---
name: create-python-bindings
description: Use for create python bindings tasks. Map signatures, subtype usability and errors. Add typed wrappers, scalar/batch tests, documentation, wheel and no-Java import checks.
---
Start with the requested component and a clean pin via `python3 scripts/project.py doctor`. Stop before implementation unless Java 1.0 and component evidence both pass.
Run `python3 scripts/project.py status` and inspect its evidence.
Map signatures, subtype usability and errors. Add typed wrappers, scalar/batch tests, documentation, wheel and no-Java import checks.

Example — Map getIDCode in docs/api.md. Exercise StereoMolecule as Molecule, nullable parse and ordered batch masks on each clean platform wheel. Save import and calculation logs in reports/local.
Negative check — reject a wheel needing a JDK. Stop and report failures in docs/handoff.md.
Finish only with linked evidence and explicit gaps.
