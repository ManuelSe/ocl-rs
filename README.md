# OCL-RS

Independent future OpenChemLib port. Java Reference Validation 1.0 is underway.
Rust is blocked until Java Reference Validation 1.0 passes.
No upstream endorsement, release or desktop parity claim.

## Quick start

Use Linux, Git, Python 3.12 with venv and a full JDK 21 (tested on 21.0.10).
First setup uses GitHub, Maven Central and PyPI. Run from the repository root.

```sh
python3 scripts/project.py setup
python3 scripts/project.py verify
python3 scripts/project.py status
python3 scripts/project.py runner < contracts/request.jsonl
```

Setup initializes a missing submodule, verifies and extracts local Maven,
installs pinned development requirements and builds Java. Repeat setup safely.
Run commands serially in a worktree because they share local build outputs.
Use the same prefix `python3 scripts/project.py` with these commands.

| Command | Result |
|---|---|
| doctor | Verify tools, lock, POM and clean gitlink |
| build-java | Build or check isolated jar, record reports/local/build.json |
| inventory | Regenerate inventory/generated.json and coverage.md |
| test-java | JUnit, transport, contracts and independent case checks |
| reference-candidate | Isolated pilot and graph observations under reports/local/candidate-* |
| verify | Tests, two captures, exact diff, mutations, inventory, skills and phase guard |
| benchmark-java | Warmed harness samples in reports/local/benchmark.json |
| history-java | Isolated builds before and after OpenChemLib PR 184, requires full submodule history |
| ensemble-java | Replay 104 seeded streams twice, check geometry, proposal frequencies and MMFF94 relaxation |
| coverage-java | JaCoCo for JUnit and graph traces, reports/local/metrics.json |
| mutation-java | Thirteen targeted source mutations across graph and numerical tests |
| upstream-check | Read-only default branch comparison in reports/local/upstream.json |
| upstream-check --local HEAD | Offline pin self-comparison, accepts another local upstream revision |
| status | Milestone, gaps, gate and next tasks |
| port-component | Refuse implementation with exit 3 |

Other successful commands exit zero. Any nonzero exit requires investigation.
Keep private inputs in ignored .private/ and never commit caches or local reports.
See [dashboard](docs/dashboard.md), [handoff](docs/handoff.md), [architecture](docs/architecture.md),
[protocol](contracts/README.md), [coverage](inventory/coverage.md),
[validation policy](docs/validation.md), [licensing](docs/licensing.md),
[API guide](docs/api.md), [extensions](docs/extensions.md) and [brief](docs/project-brief.md).

## Review evidence

See the [current dashboard](docs/dashboard.md), [handoff](docs/handoff.md)
and [differential corpus instructions](docs/chains.md). After verify, run
`python3 scripts/review.py` to recheck the pending review scope. For changed
validation inputs, run setup and inventory as applicable, then
`python3 scripts/review.py --candidate` and inspect
`git diff --no-index validation/review-inputs.json reports/local/review-candidate.json`.
Propose any reviewed scope change explicitly. This digest list records
inputs awaiting independent review. It grants no approval.
