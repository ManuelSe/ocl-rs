# Warm Java domain benchmarks

Run from a prepared Linux checkout with JDK 21 and the clean pinned
submodule. Use `python3 scripts/project.py setup` first on a new checkout.
The [driver](../scripts/domain_bench.py) leaves the pilot
`benchmark-java` command and its results alone.

```sh
python3 scripts/domain_bench.py
```

A unique local report path is printed on success. To verify a saved run,
pass that path to `python3 scripts/domain_bench.py --check`. Keep the raw
report with the run environment when comparing builds. Local reports under
`reports/local/domain-bench-*/report.json` are ignored by Git. SHA-256
covers the canonical JSON result, with additional hashes for sources,
workload, jar, resources and Gson dependency. The verifier checks them
against the checkout and build, checks every fork and timing series, and
recomputes the summaries. These hashes detect drift and accidental damage.
They provide no signature or scientific approval.

## Workload and correctness

The [plan](../benchmarks/domains.json) fixes inputs, worker counts, batch
sizes and durations. Each [Java worker](../benchmarks/DomainBench.java)
prepares its own mutable inputs outside the timing loop. The eight small
SMILES examples span a simple alcohol, aromatic ring, amino acid, amides,
ester and carboxylic acids. Every timed result is consumed by a check.
A failing computation stops the run. Each worker must agree on the
SHA-256 of its ordered expected outputs across all forks.

| Kernel | One operation | Expected result |
|---|---|---|
| ffp512 | Calculate one LongFFP512 1.2.1 descriptor from a prepared molecule | All eight 64-bit words match direct searches for the indexed keys packed most significant bit first. This checks consistency with the same toolkit. |
| carbonyl | Set the fragment and target on a reused searcher and count rigorous C=O embeddings in default mode | Exact manually enumerated carbonyl edge count. The element labels permit one orientation per double bond. |
| rigidFit | Reset two six-point arrays, fit a permuted-axis and translated pose, check all moving coordinates | Known inverse rigid transform of the [alanine geometry](alignment-audit.md). Absolute per-component error ≤ 1e−10 Å. The full mapping avoids alignment-001. |

The descriptor and search benchmarks exclude parsing. The rigid fit includes
coordinate reset to avoid timing repeated fits of already aligned inputs.
Neither solver speed nor chemical validity can be inferred for other data,
especially partial correspondences, large targets and new query classes.

## Timing protocol

Three fresh JVMs per kernel and worker count give 18 processes. The
kernel order rotates and the worker order alternates. Each JVM uses G1,
128 MiB initial heap, 512 MiB maximum heap and two active processors.
The worker counts refer to application threads. Compiler and GC threads
are separate. Each worker processes a full batch, so two workers double
the submitted operations. Inputs and checks per worker remain fixed.

Preflight includes an untimed complete batch per worker. A timed batch
includes executor dispatch, kernel calls, correctness checks and waiting
for all workers. Warm-up takes at least 1.2 s and measurement at least
0.8 s, each with at least 12 complete batches. Nanosecond durations are
retained separately for both phases. JVM process wall time also includes
startup, preflight, warm-up, output and shutdown. RSS is the Linux
VmHWM high-water mark observed after measurement, in KiB. Collector counts
and times describe the JVM up to reporting. Neither metric isolates
allocation by an individual method.

Throughput is operations divided by summed measured batch seconds within
each JVM. The report gives each fork's rate, their median, median
absolute deviation (MAD), minimum, maximum and ratio of medians for two
versus one worker. Nearest-rank p50, p95 and p99 are pooled wall times
for **batches**. A one-worker carbonyl batch covers 4,096 operations,
a descriptor batch 64, and a fit batch 2,048. These percentiles cannot
be interpreted as per-molecule latency. Forks with more batches contribute
more samples to those percentiles. With three forks the range and MAD
describe observed variability only. They do not establish a confidence
interval or prove steady-state compilation.

## Initial checks and limits

A local Linux x86-64 run on 2026-12-20 with JDK 21.0.10 and Ryzen 7 8845HS
completed all 18 JVM runs in about 42 seconds plus the doctor check.
The CPU governor was powersave and cores were shared. Relative MAD of
the two-worker carbonyl rates reached 21%. Retain slow runs. Before
comparing implementations repeat the protocol with matched CPU affinity,
governor, memory, compiler settings, corpus, precision and correctness
checks on otherwise idle hardware. Consider longer windows and more
forks as a separately versioned experiment. No cross-language or
release-performance claim follows from the development run.

The initial report was rechecked successfully. In disposable copies the
verifier rejected a changed report checksum, a divergent oracle digest,
removed warm-up samples, a negative measurement, a missing run, the wrong
fork index, a changed median, a stale plan pin and a mismatched jar hash.
For the last eight, the outer checksum was recomputed first. Changing
ethanol's expected carbonyl count from zero to one in a scratch plan
also stopped Java preflight. The preflight is limited to these inputs
and does not replace the broader Java correctness suite.
