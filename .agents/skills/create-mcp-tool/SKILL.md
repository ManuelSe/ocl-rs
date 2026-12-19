---
name: create-mcp-tool
description: Use for create mcp tool tasks. Define bounded schemas, provenance, artifacts and error handling. Exercise both transports, direct protocol tests and applicable Open WebUI paths.
---
Start with the requested component and a clean pin via `python3 scripts/project.py doctor`. Stop before implementation unless Java 1.0 and component evidence both pass.
Run `python3 scripts/project.py verify` and inspect its evidence.
Define bounded schemas, provenance, artifacts and error handling. Exercise both transports, direct protocol tests and applicable Open WebUI paths.

Example — Start from contracts/depiction.json. Compare PNG bytes and fallback structures using stdio and authenticated HTTP. Record client versions and visibility separately in reports/local.
Negative check — deny cross-user handles. Stop and report failures in docs/handoff.md.
Finish only with linked evidence and explicit gaps.
