---
name: benchmark-component
description: Use for benchmark component tasks. Freeze workloads and environment, check correctness, run warm-up and repetitions, compare throughput, latency, scaling and memory. Save raw measurements and uncertainty.
---
Start with the requested component and a clean pin via `python3 scripts/project.py doctor`.
Run `python3 scripts/project.py benchmark-java` and inspect its evidence.
Freeze workloads and environment, check correctness, run warm-up and repetitions, compare throughput, latency, scaling and memory. Save raw measurements and uncertainty.

Example — Use benchmarks/workload.json after verify. Repeat benzene runs with fixed workers, report medians and spread in reports/local and withhold performance conclusions until matched runs exist.
Negative check — reject changed checksums. Stop and report failures in docs/handoff.md.
Finish only with linked evidence and explicit gaps.
