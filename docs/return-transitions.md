# Paired conformer transitions

## Development protocol fixed before sampling

Extend the [first return study](powered.md) to the first three calls on
one generator per traversal. Keep the four input strings, atom order maps,
angle bins and generator settings. Analyze adjacent return pairs 1→2 and
2→3. A missing first return fails the run. Record a subsequent null as a
fourth category, exhausted, for that slot and all remaining slots.
Do not drop exhausted streams or count calls as independent draws.

Use 8,192 new blocks in index order. The first six bytes of SHA-256 of
ASCII `ocl-transitions-v1/i`, big endian for i from 0 through 8191, must
be distinct, nonzero and disjoint from the first return schedule. Within
each block reset every traversal to the same seed. Keep the block intact
in analysis. Repeat the whole capture in fresh JVMs and require identical
bytes. Only the first capture contributes observations.

For each compound compare the two traversals on every ordered pair of
states at each step. This gives 2 × (3 × 4 + 4 × 4) = 56 comparisons
including structural zeros. The paired indicator difference lies in
[−1,1]. The prespecified screen requires every absolute probability
difference plus its simultaneous 99% Hoeffding radius
`2 sqrt(log(112 / 0.01) / (2 × 8192))` to be strictly below 0.10.
This development margin targets a shift of one stream in ten in a
particular transition. Under independent blocks and zero effects,
a union bound on failure is
`112 exp(−2 × 8192 × ((0.10 − radius) / 2)²)`. Require this to be below
0.01 before capture. The independence assumption concerns the model of
pseudorandom blocks. No independence across transitions is assumed.

Test swapped or missing slots, changed seed, traversal or connectivity,
early termination followed by a frame, trailing input and artificial
changes to transition probabilities with unchanged marginal counts.
No claim about equilibrium populations, relaxation, or other compounds
is intended.

## Replay and results

Run `python3 scripts/transitions.py` after build-java. Each fresh Java
process gets 512 seed blocks in order. The driver uses four workers on the
first pass and six on the second. The original captures used separate
launchers with those worker counts and the same probe and seed schedule.
They ran concurrently for part of the study. Both input streams and
the replay used the unchanged pin. The committed comparator was run
against the two saved files. The [report](../reports/transitions.json)
binds the comparator, probe, build, and common SHA-256 of both streams.

Both 98,304-slot captures were byte-identical. All 32,768 streams
returned a permutation of the three basins. There were no exhausted
slots. For both molecules the two traversals had zero discordant
streams. All 56 estimated effects were zero with radius 0.04771.
The joint power bound under the model above is 0.99846 or higher.

The comparator rejected 14 damaged inputs, including changes in just
one transition while preserving every slot marginal. The test also
accepts 428 discordant blocks directed into one cell and rejects 429.
An early null followed by another exhausted slot is accepted. Sequence
counts are reported separately because equal effects alone would not
detect identical restarts of all generators.

## Additional diagnostics

The first 16 blocks reproduced all 64 initial frames from the original
probe on the new seeds. Reconstruct the four-atom chain from its edges
starting at a terminal carbon. Using the [plane-normal angle](powered.md#independent-angle-check)
on all 98,304 slots agreed with the projected bins, with deviations from
a staggered angle of at most 8° to the nearest degree.

A separate sampling diagnostic extended the original index mapping.
In a fresh Java Random per seed draw two fragment indices with bound 1,
then one index with bound 3. Use the label order negative, anti, positive
and skip repeats for at most 64 attempts per position. All labels matched.
An extra draw with bound 1 before each torsion choice changed 65,016
labels in 27,068 streams. These descriptive checks reuse a previously
observed mapping. They do not enter the prespecified equivalence test.
