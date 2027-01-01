# Vetoed ion mapping cost

Measure the public ReactionCenterMapper constructor and count readout on
identical sodium ions. Use the [frozen plan](../benchmarks/ion-mapping.json)
on the unchanged proposal parent and the isolated repair. No scoring
or graph search is timed. Each worker owns its two molecules, vetoes
and label arrays. Include clearing the output arrays and verifying all
labels in the measurement. Record elapsed wall time for the complete
batch and the time taken per worker. Use four fresh JVMs per build and
worker count, alternating which build is first, with an untimed pass
before warm-up. Reverse size order for the last two forks. Keep
hardware affinity and heap settings fixed. Record maximum RSS per JVM.
Use the median of each fork's nine batch rates, then the median and
median absolute deviation across forks. Compare like work only where
the number of assignments agrees.

Use four artificial patterns. Open has no veto matrix. Fixed blocks
the second half of the products for the first half of reactants. Forced
blocks the second half of products for the last half of reactants.
Short applies that restriction to all reactants. Each non-null veto
row refers to a single shared product mask as in ChemicalRule. Expect
identity in the first two cases, a half-length prefix in Short, and
the same prefix in Forced on the parent. Expect a half rotation of
the product labels in Forced on the repaired build. Check these exact
arrays and counts before and during the measurements.

## Recount and scope

On Linux with JDK 21 and GNU time, run with explicit jars and a new
folder. Use two separate physical cores, here logical CPUs 0 and 1.
The host ran other checks on different logical CPUs during collection.
CPU frequency, caches and memory bandwidth may be shared. Raw rows
are retained locally. They include per-worker times, batch wall time,
warm-up rows and peak memory. The reader verifies schedule and digests.

```sh
python3 scripts/test_ion_rates.py
taskset -c 0,1 python3 scripts/ion_bench.py "$parent" "$repair" "$raw"
python3 scripts/ion_rates.py "$raw" >"$raw/rates.json"
```

The script binds the exact local jars for 4a80692d and a1310f4d6.
A rebuilt jar with other metadata needs a fresh binding and report.
No archived timing is used as a pass threshold. The candidate must
be built separately. Its source is still under review.

## Measurements

A separate initial run on the earlier repair 79af5f57d gave about
5.0 complete mappings/s with one worker at 1,024 ions in Forced.
The repeated veto row was scanned for every queued atom. The
[revision](ion-paths.md) skips a scan of the same array after all its
permitted products have been visited. The earlier and later captures
used different invocations. Avoid inferring a precise speed ratio.
The original rate report has SHA-256
`d9c08a33c74f19f4df7f60c8e8237389870ebdc6063c4e73f75d49fc0de519dc`.

The table reports the revised experiment in mappings/s with median
absolute deviation. In Forced, the parent returns half as many pairs.
In Short both versions return the maximum possible half count. The
other two patterns permit a complete first pass.

| Workers | Ions | Pattern | Parent | Repair |
| ---: | ---: | --- | ---: | ---: |
| 1 | 4 | Forced | 5,236,611.9 ± 660,090.1 | 3,619,002.6 ± 635,719.8 |
| 1 | 16 | Forced | 1,027,057.8 ± 26,541.8 | 508,542.4 ± 136,158.2 |
| 1 | 64 | Forced | 129,204.9 ± 16,452.9 | 41,077.3 ± 3,629.2 |
| 1 | 256 | Forced | 10,813.2 ± 1,397.3 | 3,008.1 ± 610.7 |
| 1 | 512 | Forced | 3,065.1 ± 406.4 | 640.6 ± 43.0 |
| 1 | 1024 | Open | 872.3 ± 143.2 | 896.3 ± 102.6 |
| 1 | 1024 | Fixed | 914.5 ± 150.8 | 809.7 ± 142.9 |
| 1 | 1024 | Forced | 654.6 ± 43.3 | 219.7 ± 3.8 |
| 1 | 1024 | Short | 777.2 ± 61.6 | 615.0 ± 47.2 |
| 2 | 4 | Forced | 9,302,014.1 ± 868,607.9 | 5,210,899.8 ± 1,712,725.4 |
| 2 | 16 | Forced | 2,232,453.0 ± 28,637.3 | 770,652.1 ± 94,279.4 |
| 2 | 64 | Forced | 242,199.8 ± 73,497.3 | 76,299.2 ± 3,958.2 |
| 2 | 256 | Forced | 15,743.4 ± 3,050.8 | 4,731.7 ± 348.8 |
| 2 | 512 | Forced | 4,245.6 ± 330.9 | 1,261.6 ± 157.1 |
| 2 | 1024 | Open | 1,038.4 ± 195.5 | 1,145.4 ± 91.1 |
| 2 | 1024 | Fixed | 1,223.9 ± 198.6 | 1,294.9 ± 28.2 |
| 2 | 1024 | Forced | 954.7 ± 269.1 | 266.9 ± 25.9 |
| 2 | 1024 | Short | 1,012.3 ± 177.5 | 989.3 ± 37.9 |

Peak RSS in KiB was 84,784 and 84,504 for the parent and repair at
one worker, 85,780 and 85,944 at two. These are process peaks and
include the JVM. At 1,024 ions the revised Forced rate rose from
219.7 to 266.9 with a second worker. Dispersion and concurrent work
limit conclusions about scaling. The cost of many independent veto
rows may still be cubic. The revised report has SHA-256
`a67bc53cf679c822df59941c3b2bdff874fe4245ec6e020ed69a2c3cc4e07e0a`.
