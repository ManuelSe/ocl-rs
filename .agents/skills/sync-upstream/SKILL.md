---
name: sync-upstream
description: Use for sync upstream tasks. Diff pinned and candidate Java, map impact, compare both against native results when available, and prepare an isolated synchronization change. Never auto-promote.
---
Start with the requested component and a clean pin via `python3 scripts/project.py doctor`.
Run `python3 scripts/project.py upstream-check` and inspect its evidence.
Diff pinned and candidate Java, map impact, compare both against native results when available, and prepare an isolated synchronization change. Never auto-promote.

Example — Compare the lock to upstream/openchemlib HEAD offline first with --local HEAD. Review reports/local/upstream.json and rebuild candidates separately on identical validation/specs.
Negative check — block on unmapped paths or missing resources. Stop and report failures in docs/handoff.md.
Finish only with linked evidence and explicit gaps.
