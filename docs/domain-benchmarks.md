# Warm Java domain benchmarks

The v5 plan adds repeated carbon-13 edits to the four v3 workloads
and the v4 [MMFF94 energy and gradient checks](mmff-benchmark.md).
Six kernels with three forks at two worker counts give 36 JVMs.
Archived reports need their original protocol.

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
| stereo | Build a fresh Canonizer on each prepared input, obtain its IDCode and update the partition | Each pair has the same identity and all eight pairs differ. |

For protocol v3 each worker processes 16 prepared molecules sixteen times
per batch. The first two pairs differ by inversion of a tetrahedral carbon.
Swapping chlorine and bromine in the notation is compensated by the
opposite chirality marker within each pair. Carbon-13 gives two more
classes. Reversing the two ends of the alkene preserves its geometry.
Changing one slash switches geometry. The two alanine pairs exchange
the methyl and carboxyl branches with a compensating marker change.

Class numbers are assigned in order of first occurrence in each pass.
The expected sequence is 0, 0, 1, 1 through 7, 7. No reference IDCode
strings are needed. A new Canonizer avoids the per-instance IDCode cache.
Prepared molecules retain helper arrays. Hashing and map lookups are
included. The comparison cannot detect an encoding change that preserves
all these equivalence classes.

The descriptor, stereo and search benchmarks exclude parsing. The rigid fit includes
coordinate reset to avoid timing repeated fits of already aligned inputs.
Neither solver speed nor chemical validity can be inferred for other data,
especially partial correspondences, large targets and new query classes.

## Timing protocol

In v3 three fresh JVMs per kernel and worker count give 24 processes. The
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

## Development repeat on 2026-12-26

The benzene pilot returned the expected IDCode in all seven measured
batches of 1,000. Time ranged from 33.49 to 68.27 ms with median 36.09 ms.
The v2 workload was then measured with default affinity and twice with
`taskset -c 2,3,4,5 python3 scripts/domain_bench.py`. These four logical
CPUs belong to separate physical cores on this host. Affinity was set
only for the benchmark process and its children. CPUs remained shared.
Worker counts and the ordering of the 18 fresh JVMs per run were unchanged.

All oracle digests matched the earlier run. An independent calculation
from the raw batch times reproduced every median, MAD and p95 below.
The default report was copied and damaged in seven ways. The verifier
rejected a changed checksum, inconsistent oracle, negative measurement,
missing fork, changed median, missing warm-up and stale JAR digest.
For the last six changes the wrapper checksum was recomputed.

| Run | Seconds | Local result SHA-256 |
|---|---:|---|
| Default | 64.3 | `3877692f20a73d751b41850ea2f96b4953828f12af8d13b6c76e3698f88f06ca` |
| Fixed A | 65.2 | `ff3b0ab36d7e5d24611ac5780a990f7c736f6eaf2c860b115782460bb5a7b46d` |
| Fixed B | 64.1 | `a5140d9d245cb3d68f4c32d819508323a83898555b35c92d5ed1c886e5365baf` |

| Run | Domain | Workers | Median ops/s | MAD ops/s | Batch p95 ms | Peak KiB | Warning |
|---|---|---:|---:|---:|---:|---:|---|
| Default | carbonyl | 1 | 1,662,720 | 1,426 | 3.87 | 155,104 | no |
| Default | carbonyl | 2 | 3,117,202 | 38,808 | 3.63 | 172,252 | no |
| Default | ffp512 | 1 | 2,942 | 616 | 32.27 | 154,740 | yes |
| Default | ffp512 | 2 | 7,008 | 21 | 21.87 | 155,432 | no |
| Default | rigidFit | 1 | 408,831 | 31,073 | 7.36 | 151,916 | yes |
| Default | rigidFit | 2 | 927,115 | 16,530 | 5.11 | 184,016 | no |
| Fixed A | carbonyl | 1 | 1,600,339 | 29,335 | 4.48 | 155,172 | yes |
| Fixed A | carbonyl | 2 | 2,574,764 | 47,214 | 5.10 | 155,728 | yes |
| Fixed A | ffp512 | 1 | 3,598 | 8 | 21.03 | 154,756 | no |
| Fixed A | ffp512 | 2 | 6,851 | 108 | 23.11 | 155,436 | no |
| Fixed A | rigidFit | 1 | 451,411 | 842 | 5.83 | 151,884 | no |
| Fixed A | rigidFit | 2 | 787,068 | 60,528 | 7.79 | 169,576 | no |
| Fixed B | carbonyl | 1 | 1,719,571 | 65,855 | 3.35 | 155,116 | no |
| Fixed B | carbonyl | 2 | 3,111,196 | 119,265 | 3.80 | 155,800 | no |
| Fixed B | ffp512 | 1 | 3,590 | 48 | 23.71 | 154,772 | no |
| Fixed B | ffp512 | 2 | 6,854 | 229 | 26.68 | 155,440 | yes |
| Fixed B | rigidFit | 1 | 470,103 | 6,374 | 5.43 | 151,056 | no |
| Fixed B | rigidFit | 2 | 777,199 | 51,588 | 7.92 | 168,492 | yes |

With fixed affinity the two-worker to one-worker ratios were 1.61 and
1.81 for carbonyl, 1.90 and 1.91 for FFP512, and 1.74 and 1.65 for
rigid fit. Timing warnings moved between domains across runs. Restricting
the CPU set did not eliminate the variation. Retain all measurements
as development observations. The raw timing reports remain local.

## December 27 concurrent development run

The workload and harness at 98cbac5 were exercised on AMD Ryzen 7 8845HS w/ Radeon 780M Graphics.
Other validation jobs ran concurrently. Three fresh JVMs per configuration
completed in 74.3 s overall. At least one configuration in each domain
triggered the variation warning. These results establish reproducibility
of the output checks only. They do not support a scaling claim.

| Kernel | Workers | Median ops/s | MAD ops/s | p95 batch ms | Peak KiB | Warning |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| carbonyl | 1 | 1,702,991 | 8,600 | 4.70 | 155,156 | yes |
| carbonyl | 2 | 1,895,195 | 944,602 | 9.52 | 155,776 | yes |
| ffp512 | 1 | 3,441 | 76 | 29.22 | 154,864 | yes |
| ffp512 | 2 | 3,538 | 232 | 54.34 | 155,456 | yes |
| rigidFit | 1 | 454,225 | 591 | 7.14 | 151,072 | yes |
| rigidFit | 2 | 731,853 | 105,799 | 8.70 | 168,448 | yes |

The raw report remained local with digest
`fe45765205d57d7165fcc564db8217f653e26cc8e535824d25d47f8bb8358853`. Rechecking the saved report passed.
Nine altered copies were rejected for a bad checksum, divergent worker
oracle, changed batch size, short warmup, reordered forks, missing fork,
zero resident memory, incorrect summary and stale JAR digest.
The separate benzene pilot passed the IDCode check and took a median
53.35 ms per 1,000 records (range 48.14–74.15 ms)
over seven measured batches after three warmups.

## Report integrity follow-up

An earlier report passed verification after nine independent edits
and replacement of its outer digest. These included a zero wall time,
a preflight as long as the entire process, Boolean worker and memory
values, absent collector observations, an empty environment, an integer
in place of a Boolean summary, and replacement of the carbonyl or rigid
fit digest in every fork. These were local synthetic corruptions.

The revised check requires the exact report and row fields, integral
counts, recorded JVM and machine context, a UTC time, nonnegative load,
distinct processor IDs, and named collector observations. An unsupported
collector measurement may be −1. The process time must cover preflight,
warmup and measurement. The total wall time must cover the sequential
process times. A changed plan, provenance or summary must fail even when
Python would compare the two values as equal. The ordered record
measurements share these checks and retain their separate output files
and uptime controls.

Recompute the carbonyl count digest from the independent counts in the
plan and the rigid target digest from the prescribed coordinates using
double precision. Replay the FFP key searches in a separate untimed
process. The last check uses OCL's own search and key data and cannot
provide independent scientific validation. All three catch a consistently
replaced digest in the report. The updated driver and verifier have new
source hashes. Older reports should be read with the matching historical
commit. Always retain the machine and load data alongside timings.

## December 27 verification run

All 18 JVM runs completed in 93.54 seconds. The saved
report passed a separate replay check. The one-minute load average
was 30.96 with parallel validation and conformer work in progress.
The working tree at 2ffe07e included uncommitted changes. These results
exercise the measurement and reporting paths only. Ratios compare
the two-worker and one-worker medians. The rate and its median
absolute deviation are in operations per second. Times are per batch.

| Work | Workers | Median | MAD | p50 / p95 / p99 ms | Peak KiB | Variable | Ratio |
| --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| carbonyl | 1 | 762,860 | 12,116 | 5.01 / 10.70 / 16.06 | 154,976 | yes | — |
| carbonyl | 2 | 659,047 | 61,044 | 10.05 / 18.60 / 23.98 | 155,612 | yes | 0.86× |
| ffp512 | 1 | 1,651 | 150 | 36.38 / 56.25 / 71.51 | 154,608 | yes | — |
| ffp512 | 2 | 2,296 | 331 | 57.10 / 71.66 / 77.10 | 155,268 | yes | 1.39× |
| rigidFit | 1 | 231,726 | 2,561 | 8.30 / 13.38 / 18.72 | 151,616 | no | — |
| rigidFit | 2 | 228,939 | 46,366 | 16.83 / 25.84 / 31.03 | 151,736 | yes | 0.99× |

The local report payload has SHA-256
`28db77f85e03386535de94df74a6c63b3894027f4d3a9499a448c02ca29d9166`.
The Java driver has SHA-256
`41ec4b2aac21053b322802f4c6c229ae2eff50309073a5d5688bda757ee5ac33`.

All nine altered copies described above were rejected after their outer
digests were recomputed. The separate benzene pilot retained the IDCode
`gFp@DiTt@@@` with a median of 66.14 ms per 1,000 records after three
warmups, ranging from 47.87 to 74.18 ms over seven measured batches.

## December 29 stereo benchmark

Protocol v3 completed 24 fresh processes in 117.1 seconds at commit
0033697. The saved report passed a separate replay. Both benchmark
test modules passed four tests each, including replacement of all
stereo digests at once. On private copies of the input, replacing
the second ligand ordering with its mirror, removing both isotope
labels in one pair, swapping an alkene geometry and switching an
alanine configuration each stopped the JVM at the partition check.

The initial one-minute load was 21.96 with parallel validation active.
No scaling claim is made. Rates and median absolute deviations are
in operations per second. Batch latencies are in milliseconds.

| Work | Workers | Median | MAD | p50 / p95 / p99 ms | Peak KiB | Variable | Ratio |
| --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| carbonyl | 1 | 679,979 | 28,837 | 5.72 / 9.30 / 13.30 | 154,688 | no | — |
| carbonyl | 2 | 1,594,455 | 197,392 | 5.39 / 9.02 / 11.32 | 155,312 | yes | 2.34× |
| ffp512 | 1 | 2,167 | 194 | 31.62 / 45.88 / 54.91 | 154,372 | yes | — |
| ffp512 | 2 | 3,001 | 307 | 37.66 / 57.82 / 113.97 | 171,372 | yes | 1.38× |
| rigidFit | 1 | 202,998 | 16,168 | 9.23 / 14.03 / 28.30 | 150,420 | yes | — |
| rigidFit | 2 | 290,578 | 75,604 | 10.25 / 23.22 / 63.09 | 150,468 | yes | 1.43× |
| stereo | 1 | 171,621 | 45,944 | 1.14 / 2.52 / 11.09 | 157,472 | yes | — |
| stereo | 2 | 158,522 | 11,108 | 1.27 / 4.34 / 10.47 | 160,992 | yes | 0.92× |

The local report payload has SHA-256
`47eeaf490b521be1864f9674c08d12390ba4813df3e67f57b0f7a0ff8bf4ca67`.
The separate benzene pilot retained `gFp@DiTt@@@` with a median
of 59.51 ms over seven measured batches after three warmups.
Use the historical verifier for older protocols.

## Repeated edits in v5

For the four constitutional isomers of butanol, one edit labels a
carbon with mass 13, reads its identity, removes the label and checks
the original identity again. Each worker cycles through the sixteen
sites eight times per batch. The timed checks use strings from fresh
builds prepared outside the loop. The expected partition comes from
the carbon graph rooted at oxygen. The straight-chain primary and
secondary alcohols each have four inequivalent sites, isobutanol has
three and tert-butanol two. See also the [larger tree panel](labelled-trees.md).

The local 121.5 s run passed independent report verification. Changing
the orbit checksum and recomputing the outer digest was rejected.
The seven pilot measurements had a median of 43,832,786 ns.

| Workers | Median edits/s | MAD | Peak RSS KiB | Batch p95 µs |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 204,257 | 3,217 | 159,820 | 1,228 |
| 2 | 360,100 | 22,462 | 160,676 | 1,348 |

The observed ratio was 1.76. Both series triggered the variation
warning. Carbonyl, FFP512 and MMFF94 also triggered warnings during
concurrent conformer collection. Keep this as a workload check only.
The local report digest was
`3683b801561f2f729e5e00b7b87e04dd014ae3f8f4b0f50b0e23de3f69e07510`.
