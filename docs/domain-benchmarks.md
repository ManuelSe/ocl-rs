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
Protocol v2 uses HotSpot's `-Xbatch` to wait for requested compilation.
This reduces overlap with background compilation. A later compilation
during measurement still contributes to elapsed time.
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

The report includes a late-to-early timing ratio per fork using the median
of the last and first complete thirds of measured batches. A warning is
printed if this ratio leaves [0.8, 1.25] or the fastest fork exceeds
1.25 times the slowest. These reciprocal bounds flag variation worth
investigating. They are a reporting convention only. No observations
are removed and the flag is unrelated to the scientific gate.

## Initial checks and limits

An initial v1 Linux x86-64 run on 2026-12-20 with JDK 21.0.10 and Ryzen 7 8845HS
completed all 18 JVM runs in about 42 seconds plus the doctor check.
The CPU governor was powersave and cores were shared. Relative MAD of
the two-worker carbonyl rates reached 21%. A repeat agreed on all 18
oracle digests yet the single-worker rigid fit median rate fell by about
78%. Several forks became much faster late in measurement. This prompted
the v2 compiler setting and drift indicator. Keep v1 and v2 timing
results separate. Retain slow runs. Before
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

The first v2 run on the same machine took 65.4 seconds plus doctor.
All 18 oracle digests matched v1 and the nine altered reports were
rejected again. The two-worker search rates spanned 2.36–3.18 million
operations/s and triggered the instability warning. No other group
crossed the warning threshold in this one run. This does not isolate
the effect of compiler policy from external load.

## Development repeat on 2026-12-21

The v2 run took 64.7 s. Both the saved report and its recomputed
summaries passed verification. A changed checksum was rejected. The
separate single-worker benzene pilot returned the expected identity.
Seven batches of 1,000 took 27.45–54.49 ms with a median of 31.35 ms.

| Domain | Workers | Median ops/s | Fork range | Batch p95 ms | Peak KiB |
|---|---:|---:|---:|---:|---:|
| Carbonyl | 1 | 1701759 | 1693950–1721864 | 3.01 | 154860 |
| Carbonyl | 2 | 3173436 | 3044251–3201439 | 3.55 | 171992 |
| FFP512 | 1 | 3538 | 3380–3557 | 24.45 | 154500 |
| FFP512 | 2 | 6784 | 6781–7081 | 21.40 | 155172 |
| Rigid fit | 1 | 452521 | 373900–471526 | 6.90 | 151660 |
| Rigid fit | 2 | 853433 | 552862–888364 | 8.67 | 151676 |

Two-worker rates were 1.86, 1.92 and 1.89 times the corresponding
one-worker rates. Fingerprinting and rigid fitting triggered drift or
spread warnings. The host was shared. Treat the results as development
measurements only. Raw samples remain in the local reports directory.
