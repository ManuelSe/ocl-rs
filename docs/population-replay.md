# Replay of the three returned-conformer panels

The [population protocol](population-audit.md) prescribes an ordered seed plan.
The original Python reader inferred the stress and holdout order from the
observations. Reversing the 64 holdout blocks or shifting every seed by one
still passed. Two different butane basin labels could be exchanged without
changing the histogram. Boolean values could also be read as energies.
These were gaps in the reader. No error in the pinned Java outputs was found.

## Reproduce

Use the paired JSONL files from `python3 scripts/project.py population-java`.
Run these commands from the repository root after building the pinned JAR.

```sh
python3 scripts/test_population_replay.py
python3 scripts/population_replay.py reports/local
python3 scripts/test_population_replay.py --captures reports/local
```

The [reader](../scripts/population_replay.py) requires two distinct files
per panel, equal bytes and the original [aggregate](../reports/populations.json)
including all three capture hashes, the JAR, pin, probe and suite. It prints
a summary and input digests to standard output. No receipt is replaced.

The signed 64-bit draws are regenerated in Python and compared in order.
The seed test uses a separate JDK 21 check. Concatenate the decimal results
of `SplittableRandom(start).nextLong()` with one LF per result. Use fresh
generators for (20261220, 1024), (20261222, 64) and (20261223, 64), where
the second value is the draw count. All 1,152 values matched individually
and were distinct from the short panel seeds 7, 53 and 212.

A signed angle is calculated down the central bond using the projected dot
product and the signed triple product. Butane must be within 30° of a
staggered orientation, excluding the endpoints. The geometric bins must
agree with the recorded labels and the simultaneous 99% balance check.
Checks also cover alkene configuration, alcohol handedness and relaxed
rotamers, strict numeric energies, descent and butane energy ordering.
Units and numerical limits follow the original protocol.

## Result and limits

Both replays matched on 138 population, 1,600 stress and 448 holdout
frames. The 1,024 additional first returns gave counts 349, 355 and 320.
Four lightweight tests passed. The full run passed all 12 tests, including
a control where all 448 holdout frames were replaced with stress frames
bearing the original holdout seed labels. That copy passed geometric checks
and failed the stored digest comparison even with both files changed.

The holdout uses fresh seeds on known structures. Similar coordinates
across seeds are allowed. This audit relies on custody of the original
manifest. It cannot authenticate a replacement manifest or reconstruct
the molecular graph, minimizer status or complete distance checks from
the coordinate arrays alone. No scientific sign-off is implied.
