# Bootstrap handoff · 2026-12-19

**Ready for Java validation. Rust CLOSED.** The Java pilot is provisional.
Global domain coverage, gate evidence and independent review are missing.
No Rust, bindings, deployment or publication. Start with [decisions](decisions.md).

## Reproduction

Linux x86_64, Git 2.43.0, Python 3.12.3, Maven 3.9.9, OpenJDK 21.0.10.
Pin 2026.12.1 at 8b796f0e9e24d0e216baf42419806ed62f863ccf.
Observed master 9cb9923fa12d12cf5bf4cbf466fcb8e04b927f23 changes only
pom.xml to 2026.12.2-SNAPSHOT. Leave the lock unchanged.

```sh
python3 scripts/project.py setup
python3 scripts/project.py doctor
python3 scripts/project.py verify
python3 scripts/project.py benchmark-java
python3 scripts/project.py upstream-check --local HEAD
python3 scripts/project.py upstream-check
python3 scripts/project.py status
```

See [command index](../README.md) and [evidence paths](../reports/bootstrap.md).
Local build SHA-256 e11b6207c78d1548bc5b8e71e95fbf02a7e744caaa0101fcb793a0a7955cdced.
Provisional payload SHA-256 52a924a3e4d9628efab55d9dd83c32e00698761c281a58527cc24d34a9bf3ec8.

## Evidence

- 8 JUnit tests, zero failures or skips. Six relations cover traversal, mirror,
  E/Z, ring edit, hydrogen mapping and custom labels. Decode round trip and
  mixed batch tested separately. Transport includes fragmented input, bad JSON,
  invalid UTF-8, oversized line, unknown operation and recovery.
- 36 distinct SMILES in 26 categories. 35 successful rows, 32 distinct observed
  identities and 1 null. See [pilot](pilot.md) for normalization, permissive
  parsing and the additional labelled IDCode case. 18 independent assertions.
- Two fresh Java captures match each other and provisional observations.
  Six detected mutations cover IDCode, count, omission, type, schema and
  duplicate identity. Zero recorded deviations or unexplained comparison failures.
- Benchmark verifies 3 warmup and 7 measured rounds of 1,000 single-worker
  benzene parses and encodings with output checks. No speed comparison.
- All 11 skills validated and discovered by a fresh Codex app server.
  Port guard exits 3. Synthetic batch, MCP depiction and artifact checks only.
- Local verification includes a disposable recursive clone of the uncommitted
  proposed tree and repeated setup. Hosted Actions, independent scientific review,
  SDK and Open WebUI integration, full corpora and release benchmarks remain unrun.

## Gaps and ordered Java backlog

[Inventory](../inventory/coverage.md) covers 911 sources, 85 resources,
22,178 declarations, 13,582 public entries, 11 mapped and 13,571 unmapped.
748 dependency groups, 2 partial, 0 complete, 0 exclusions, 0 parser failures.
Resolve 61 unmatched non-public constructors, 1,342 compiled-only entries,
45 possible dynamic expressions and 28 resources without literal links.
Keep desktop work deferred. [License review](licensing.md) remains open.

1. Expand stateful graph and helper tests across H variants, charge, deletion,
   copies and permutations. Compare fresh equivalents and document mappings.
2. Extend stereo and IDCode across permutations, labels, undefined and enhanced
   stereo and lossless file formats. Investigate parser permissiveness.
3. Reproduce issue 183 and PR 184 with isolated historical builds and independent
   pre-minimization geometry bounds. Follow [validation policy](validation.md).
