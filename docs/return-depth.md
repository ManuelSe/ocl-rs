# Return depth under two torsion samplers

## Development design fixed before sampling

Use [the two-rotor inputs and sector definitions](two-rotors.md).
For each seed initialize a fresh generator for each of the four mapped
SMILES traversals under each of two strategies. Use pure random sampling
and the likelihood-weighted random sampler with the same 400-set ceiling,
no cache and no fragment minimization. Record the first ten return slots
before any additional energy minimization. Require a first pose. After the first null pad the
rest of that traversal with exhausted markers. Count exhausted slots as
their own state. Report early exits, ties and within-block discordance.
Do not infer which rejection mechanism produced a null.

Schedule 12,288 ordered seed blocks. Use the first six bytes of SHA-256
of ASCII ocl-return-depth-v1/i for zero-based decimal i as a big-endian
unsigned integer. Require distinct, nonzero seeds and no overlap with
the three earlier paired schedules. Repeat the capture in independent
JVMs with a different number of workers. Require byte identity and count
only the first pass.

Within each strategy and compound compare the two traversals at every
slot on every state, including exhausted. There are 2 × 2 × 10 × 10 = 400
contrasts. The paired indicator difference is in [−1, 1]. With n blocks
and k contrasts, use simultaneous 99% Hoeffding radius
sqrt(2 log(2k / 0.01) / n). Require every absolute difference plus the
radius to be strictly below 0.10, the earlier coarse development margin.
The family failure bound at zero effects, 2k exp(−n (0.10 − radius)² / 2),
must be below 0.01 before capture. Treat blocks as independent draws for
this model. No independence within a block is assumed. The design tests
traversal sensitivity, including later returned poses. It does not
require uniform torsions, equality across strategies, coverage of every
possible state or a thermal distribution.

The likelihood-weighted sampler starts with a most probable proposal
and changes sampling on retries. The generator may repair collisions
and return second choices. The torsion-set limit is also bounded by
the available permutations. These are returned poses, not samples
from a specified equilibrium law.

## Reproduction

After build-java run `python3 scripts/return_depth.py`. The two sets of
48 JVMs each process the same ordered shards of 256 seeds, first with
eight workers and then with twelve. The replay checks changes in process
scheduling. It cannot test repartitioning or concurrent use of one JVM.
An initial three-worker attempt was stopped before its first shard was
recorded for throughput reasons. No seeds were changed.

`python3 scripts/test_return_depth.py` checks the prespecified power
bound and the two adjacent integer counts at the strict boundary. It
also challenges the parser with missing, invalid and post-exhaustion
records. A synthetic shift affects only the weighted chlorine case and
must be detected in both the pose and exhaustion categories.

## Independent recount

After both captures and the comparison, run
`python3 scripts/audit_return_depth.py`. The recount reconstructs the
path for each traversal, checks the element order and graph, then uses
the oriented angle between plane normals for each torsion. The open
interval from 0.5 to 2.5 Å is a corruption guard for the four bonds
in these two molecules. It is not a general chemistry criterion.
A pose within 1e-10 radians of a state boundary requires investigation.
The audit verifies the count and order of comparisons, discordances,
exhaustion, block counts, hashes and the decision for every contrast.
Ordinary verification runs synthetic controls and recounts the compact
state archive. The slow Java capture and the independent geometric
remeasurement are separate commands.

## Observation on December 27

Both passes of 983,040 ordered slots were identical, with raw SHA-256
`3700bb1187efeec75f6887c59eea39fd31977d7bf93399d5e6410724378687ec`.
Only one pass contributes to the [results](../reports/return-depth.json).
The independent plane-normal calculation confirmed 883,456 poses and
99,584 exhausted slots, including padding. No angular ties were seen.
There were zero discordant paired sequences in any of the four groups.
All 400 observed absolute frequency differences were zero. The 99%
simultaneous radius of 0.04286642 is below the development margin of
0.10. The lower bound on power at zero is 0.99999844 under the stated
sampling assumptions.

Each row below counts one traversal per block. Its partner gave the
same counts. All returned at least seven poses. None returned ten.

| Strategy | Molecule | Seven poses | Eight | Nine | Distinct sequences |
| --- | --- | ---: | ---: | ---: | ---: |
| Pure random | Pentane | 0 | 7 | 12,281 | 12,071 |
| Pure random | 1-chlorobutane | 0 | 7 | 12,281 | 12,071 |
| Likelihood weighted | Pentane | 17 | 477 | 11,794 | 5,280 |
| Likelihood weighted | 1-chlorobutane | 0 | 115 | 12,173 | 6,136 |

No ordered state was repeated before exhaustion within any stream.
As an exploratory pairing check, rotating the second traversal by
one seed caused 12,288 sequence differences in each row except
weighted pentane, which had 12,284. Under pure random selection the
two compounds gave identical sequences within each seed. Under weighted
selection they differed in 12,137 blocks. Every weighted first pose
fell in state zero. All nine states were represented in the first slot
under pure random selection. Seed pairing matters. The two compounds
cannot be treated as independent replications of this result.

## Compact replay

`python3 scripts/depth_archive.py` checks the [index](../reports/return-depth-index.json)
and compares the [ordered state rows](../reports/return-depth.txt)
with all 400 cells, paired discordance and the stopping rule. Each row
has the decimal seed, one space and eight ten-digit streams. Pure
random comes first, then likelihood weighted. Within each strategy
the order is CCCCC, C(CCC)C, CCCCCl, ClCCCC. The digit is three times
the first sector plus the second, with 9 reserved for exhaustion.

To regenerate after the two local captures and independent recount,
run `python3 scripts/depth_archive.py --export`. It writes only under
`reports/local`. The archive retains state and seed association. The
original coordinates are required to recheck the angle assignments.
The index catches drift and provides no independent authentication.

Twelve archive edits were rejected. They covered count, state, group,
decision, type and source changes, unexpected fields, wrong key order,
a resumed stream, an altered state and a damaged checksum. All except
the checksum case used recomputed hashes. An initial trial imported
the older local helper and accepted a Boolean tie count. Repeating
with the repository module rejected it. The stricter type checks
also distinguish a Boolean state or decision from a number.

## Early returns and retry limits

These additional checks were chosen after the capture. They do not
alter the development margin, block count or decision. Two new captures
covered every one of the 1,246 streams with fewer than nine poses and
the first 16 complete streams in each of the eight groups. Both
[passes](../reports/return-stops.json) gave the same [records](../reports/return-stops.txt)
using four and three workers. Each row lists seed, strategy, traversal,
counted poses, reported poses, potential poses, permutations, generated
sets and the reported failure counter. All streams reported nine
permutations. The 34
seven-pose streams and 1,212 eight-pose streams produced exactly that
many sets. All reported failure counters were zero, including the 128
nine-pose controls. This does not exclude steric adjustments. For
example, the strategy checks the previous strain only after the
maximum-count exit and compares it with a threshold. The stored
sectors also allow angles displaced from their original peaks. Rerun with `python3 scripts/return_stops.py`.

The random strategy explicitly allows a stop after 64 unsuccessful
attempts to draw a new index set. For the pure random arm, an
[independent draw model](../validation/differential/UniformStop.java)
uses Java Random and a nine-entry seen table. It consumes three
single-choice draws for the rigid fragments and two three-way torsion
draws per attempt. No OCL classes are used. The predicted count
matched each of the 49,152 pure random streams, including the seven
early seeds shared between compounds and traversal orders. This
model does not cover the weighted arm.

```sh
java validation/differential/UniformStop.java <reports/return-depth.txt
```

The output was `12288 7 [1, 0, 0]`. Compared with the 64-attempt model,
one seed changed with 63 attempts and none with 65. The middle count
is the number of mismatches with observed stream lengths. To distinguish
both boundaries, scan positive seeds in order for the first counts
that differ between adjacent limits in the draw model. The resulting
[separate tests](../validation/java/src/test/java/UniformReturnTest.java)
require nine returns at 24061 and eight at 22578. These two cases are
diagnostic controls outside the statistical sample.

## Post-hoc draw model

Run `java -Xmx128m validation/differential/TorsionDrawAudit.java` from
the repository root. This [standalone model](../validation/differential/TorsionDrawAudit.java)
uses no OCL classes. The input peak pairs in COD rows 228 and 325 are
68° and 180° with frequencies 9 and 91, and 65° and 180° with frequencies
45 and 55. Including the reflected side peak gives totals of 109 and
145. The first rotor uses row 228. The second uses 325 for chlorobutane
and 228 for pentane. The [Java controls](../validation/java/src/test/java/WeightedDrawTest.java)
check the identities, angles and normalized weights for both traversals.
These weights and the absence of a local weight adjustment are specific
to these fragments.

For weighted selection start with two anti torsions. At attempt k of
a new set, interpolate from the tabulated probabilities towards equal
probabilities with weight k/64. Draw once for each of three single-state
fragments before drawing both torsion indices. Reset the attempt counter
after each distinct pair. Compare the entire predicted sequence with
the stored sequence including the stop position. The positive OCL
torsion convention corresponds to a negative oriented projection in
the archive. Both signed sectors are checked.

| Model change | Differing streams of 98,304 |
| --- | ---: |
| Unchanged | 0 |
| Draw uniformly after the initial weighted pose | 49,082 |
| Leave weights fixed through retries | 39,892 |
| Skip the three fragment draws | 98,294 |
| Use the carbon row for chlorine | 24,274 |
| Reverse both torsion signs | 98,304 |

The midpoint test uses 64 × 3 × total equally spaced points at each of
65 interpolation levels, including both endpoints. This gives integer
bin counts at every level. A separate test checks exact threshold
ownership and the next representable value. Four builds passed all
three tests. Both [targeted mutations](mutations.md#weighted-selection)
were detected. The two archive test modules also repeat the corruption
checks and reconstruct the selection and all six counters for each of
the 1,374 stop records.

A separate review of angle differences found 7,313 pure random and
7,255 weighted pentane pairs with a circular difference above 0.0001°
in at least one mapped torsion. The maximum was 48°. For example, at
seed 156198110293624, pure random slot two, the two traversals give
(+44°, −92°) and (+92°, −92°). Both belong to state 5. No chlorobutane
pairs differed at that threshold. The development criterion was fixed
on categorical states before capture and remains unchanged.

## Continuous angles

With the original local capture in `reports/local/return-depth-1.txt`,
run `python3 scripts/audit_return_angles.py` and compare
`reports/local/return-angles.json` with the [archived counts](../reports/return-angles.json).
The [audit](../scripts/audit_return_angles.py) checks the capture hash,
recomputes signed torsions and checks the archived states and stops.

Across 883,456 returned frames, reversing rotor order changes 589,176
sector codes. Reversing signs changes 785,152. There are 97,806
pentane frames away from the nominal angles. In the selected keys
1,634 of 11,086 frames have offsets. Counts in `offPeakAngles` refer
to individual angles by rounded absolute value in degrees.

Each row of `differences` gives strategy (2 pure, 3 weighted),
compound (0 pentane, 1 chlorinated), the larger of the two circular
angular differences in degrees and pair count. Each difference is
within 0.0001° of an integer. The 14,568 nonzero pairs differ by 8°,
40° or 48°. All are pentane. Agreement on sectors cannot establish
angle equality. The generator's failure count also cannot rule out
collision handling.

## Distance differences within sectors

The [distance check](../scripts/return_distances.py) uses the development
capture described above. Run `python3 scripts/return_distances.py` and
compare `reports/local/return-distances.json` to the
[recorded summary](../reports/return-distances.json). This exploratory
analysis adds no acceptance threshold to the original sector study.

For each pair, compare all ten distances between the five mapped heavy
atoms. The largest absolute distance difference is invariant to rigid
motion. For pentane take the smaller maximum under the original and
reversed correspondences, since the ends can be exchanged. Chlorine
fixes one end of the other chain. Reflection also preserves distances,
so the signed angle check remains necessary.

There were 441,728 pairs of returned poses. The remaining 49,792
paired slots had two exhausted markers. Report strict exceedances
in ångströms. An angle difference is classified as zero within 0.0001°.

| Comparison | Same angles | Different angles |
| --- | ---: | ---: |
| Returned pairs | 427,160 | 14,568 |
| Largest difference after allowed end exchange above 0.01 | 245,002 | 14,568 |
| Largest difference after allowed end exchange above 0.1 | 0 | 14,568 |
| Largest difference after allowed end exchange above 0.5 | 0 | 1,820 |
| End-to-end difference above 0.1 | 0 | 14,568 |

The largest difference over bonds and two-edge paths was 0.03504 Å.
The largest end-to-end difference was 0.49533 Å. To isolate the effect
of the two dihedrals, rotate each distal suffix about its directed inner
bond to replace both angles by those of the other pose. Check assigned
angles within 10⁻⁸ degrees and all distances spanning one or two bonds
within 10⁻¹⁰ Å. Repeat in the opposite direction. In all 29,136 swaps,
the change in end-to-end distance exceeded 0.1 Å in the observed direction.
The largest remaining absolute end-to-end difference was 0.06925 Å
rounded up. This geometric substitution does not identify which step
of conformer generation produced the angles or show a sampling defect.
