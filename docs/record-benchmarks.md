# Ordered molecular record benchmarks

Run `python3 scripts/record_bench.py` after setup. Verify the resulting
local JSON with `python3 scripts/record_bench.py --check PATH`. The
[plan](../benchmarks/records.json) and [Java worker](../benchmarks/RecordBench.java)
are separate from the [kernel measurements](domain-benchmarks.md).

## Inputs and observables

Each worker processes 512 UTF-8 records per batch. Unique decimal
ordinals precede eight repeated pilot identifiers. The SMILES come from
the [requests](../validation/specs/pilot.json). Expected IDCodes come
from [previously captured observations](../validation/reference/provisional.json).
They are never calculated from timed outputs. The replay check is separate from
independent chemical validation. Benzene, naphthalene, sodium chloride,
glycine and pairs of enantiomers and alkene isomers have fixed positions.

| Arm | Timed work | Check inside every batch |
| --- | --- | --- |
| copy | Read a cached file, write a second file and read it back | Exact input bytes |
| memory | Read TSV from bytes, parse SMILES, prepare ring helpers, obtain IDCodes and encode TSV | Exact ordered output bytes |
| batch | Combine input file read, conversion, output file write and readback | Exact ordered output bytes |

These are small warm files with no forced disk synchronization. No
uncached storage claim follows. The parser and molecule are fresh per
row. The full comparison includes record IDs, delimiters and line
boundaries. Each worker owns its input and output files. At two workers
the reported batch is 1,024 records. Throughput counts both workers.
The readback is part of the timed cost. Subtracting arms would not
isolate parser cost.

## Timing and verification

Three interleaved forks per arm and worker count use the fixed heap,
collector, warmup rules and batch timer of the kernel harness. JVM
uptime sampled on entry includes the management bean initialization.
Preflight includes setup and one complete checked operation per worker.
Process wall time includes startup, measurement and exit. The summary
uses medians and median absolute deviations across forks. Percentiles
refer to whole batches, including dispatch. Peak RSS is the JVM high
water mark. Warnings use the same fork spread and early-to-late rules
as the domain measurements.

[Fast controls](../scripts/test_record_bench.py) run under project
verification. Synthetic timings never enter reports. A consistent but
incorrect output digest across every fork is rejected against the
frozen bytes. A separate local preflight replaced the expected output
with four altered copies. Removing a row, adding a duplicate, reversing
order and swapping only the IDCode on one enantiomer each failed in
both conversion arms. All eight failures reached the byte comparison.

## December 27 replay

### Default affinity

At ef4aa17 on AMD Ryzen 7 8845HS w/ Radeon 780M Graphics, 87.4 s overall.
The medians across the 18 processes were 59.0 ms
at JVM entry, 2207.2 ms in preflight and
4.80 s process wall time. Report digest
`b46578f499bd7d89b6bfa775455ffa6e18608bb5188a48e0e3b9d230216ba756`.

| Arm | Workers | Records/s | MAD | p50 ms | p95 ms | p99 ms | Peak KiB | Warning |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| batch | 1 | 25,334 | 3,726 | 12.510 | 42.338 | 73.621 | 165,276 | yes |
| batch | 2 | 94,914 | 32,196 | 8.155 | 32.916 | 63.344 | 207,876 | yes |
| copy | 1 | 6,116,880 | 773,007 | 0.075 | 0.129 | 0.444 | 134,992 | yes |
| copy | 2 | 13,436,160 | 2,440,717 | 0.064 | 0.218 | 0.269 | 135,704 | yes |
| memory | 1 | 34,988 | 6,328 | 8.687 | 29.622 | 41.982 | 165,900 | yes |
| memory | 2 | 163,827 | 5,360 | 5.714 | 23.111 | 57.105 | 202,264 | yes |

### Two physical cores

At ef4aa17 on AMD Ryzen 7 8845HS w/ Radeon 780M Graphics, 88.8 s overall.
The medians across the 18 processes were 66.0 ms
at JVM entry, 2267.5 ms in preflight and
4.74 s process wall time. Report digest
`5b63a0a71d8f5709cd95b96a8454f93956145d1c8b256d0e6c929a19c3916f2b`.

| Arm | Workers | Records/s | MAD | p50 ms | p95 ms | p99 ms | Peak KiB | Warning |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| batch | 1 | 31,952 | 6,884 | 11.462 | 39.010 | 67.340 | 166,132 | yes |
| batch | 2 | 52,259 | 12,808 | 18.665 | 45.236 | 50.781 | 190,404 | yes |
| copy | 1 | 4,181,991 | 1,434,491 | 0.066 | 0.131 | 0.605 | 135,020 | yes |
| copy | 2 | 5,495,116 | 2,137,270 | 0.091 | 0.236 | 0.609 | 135,636 | yes |
| memory | 1 | 50,428 | 17,449 | 7.653 | 22.414 | 44.312 | 166,176 | yes |
| memory | 2 | 97,869 | 31,282 | 8.802 | 31.002 | 58.791 | 183,140 | yes |

The second run used `taskset -c 2,4` on separate physical cores.
Other validation work shared the host. Timing variation persisted.
The reports were rechecked locally. They provide no speedup or parity
claim. CPU isolation and a larger corpus remain open.

## December 27 verification run

All 18 JVM runs completed in 134.51 seconds. The saved
report passed a separate replay check. The one-minute load average
was 39.05 with parallel validation and conformer work in progress.
The working tree at 2ffe07e included uncommitted changes. These results
exercise the measurement and reporting paths only. Ratios compare
the two-worker and one-worker medians. The rate and its median
absolute deviation are in records per second. Times are per batch.

| Work | Workers | Median | MAD | p50 / p95 / p99 ms | Peak KiB | Variable | Ratio |
| --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| batch | 1 | 18,900 | 1,704 | 17.03 / 63.72 / 76.44 | 169,620 | yes | — |
| batch | 2 | 41,951 | 5,753 | 23.24 / 53.03 / 95.82 | 172,076 | yes | 2.22× |
| copy | 1 | 3,093,169 | 523,945 | 0.10 / 0.16 / 2.20 | 134,704 | yes | — |
| copy | 2 | 4,812,720 | 357,357 | 0.18 / 0.30 / 1.87 | 134,704 | yes | 1.56× |
| memory | 1 | 22,381 | 4,842 | 16.38 / 55.13 / 128.14 | 170,716 | yes | — |
| memory | 2 | 37,115 | 2,770 | 27.80 / 55.15 / 130.64 | 203,012 | yes | 1.66× |

The local report payload has SHA-256
`61348e67d3fbde8e1b59d3ebf2bdf714c4f2cd17ec5d4ff80ea3409bcc017eb7`.
The Java driver has SHA-256
`038bff59d2705e1cb726f1a7069e2e1394bf3f6bde9bb5c63c4ae9bbf7e29240`.
