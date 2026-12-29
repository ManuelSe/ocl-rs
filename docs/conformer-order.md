# Order of consecutive conformer returns

## Development design

Before collecting the sample, a single seed (1) was used to check the
record format. It gave three returns followed by two nulls for each
input. Use the same four synthetic inputs, analysis order, generator
options, geometry checks and signed basins as the [first-return
study](powered.md). The new seed schedule takes the first six bytes
of SHA-256 of ASCII `ocl-sequence-v1/i` in big-endian order for
i = 0 to 8191. Reject zero, repeats and overlap with the prior seeds.
Do not pool the two studies.

Within each seed and traversal keep all five calls, including nulls.
Require three poses in different staggered basins followed by two
nulls as a challenge for these single-rotor inputs. A null records
exhaustion according to the generator strategy. Exhaustive enumeration
is a development hypothesis for these inputs, not an API guarantee.
No early exhaustion or fourth pose may be removed to achieve a pass.
Record all raw calls twice and compare bytes before inference.

Analyze six possible orders of the three basins. Uniform selection
among remaining staggered alternatives motivates a 1/6 target per
order in each butane traversal. For both compounds compare the paired
order probabilities between traversals. No uniformity assumption is
made for chloropropane. Use 24 simultaneous two-sided Hoeffding
bounds at family error 0.01. A frequency has range width one, a paired
difference has width two. For width w require the absolute effect plus
w sqrt(log(48/0.01)/(2 × 8192)) to lie strictly below 0.05 w. These
margins screen for shifts of five percentage points in one probability
or ten in a traversal contrast. Require a joint power lower bound above
0.99 at zero effects before collection. Treat seeds as independent
blocks under a pseudorandom sampling model. Never count the three
returns within a sequence as independent draws.

## Pinned development observations

Run `python3 scripts/conformer_order.py` on the prepared build. The
[probe](../validation/ensembles/SequenceProbe.java) reports the four
atomic numbers and coordinates, six bond orders and explicit end
markers. The [analysis](../scripts/conformer_order.py) compares two
calculations of each basin, by projection and by oriented plane
normals. The first-return checks also apply to the later frames.
A means anti, P positive gauche and N negative gauche.

All 8,192 blocks completed, with three distinct basins followed by
two null calls in every stream. Each row of this table applies to
each of the four inputs separately.

| Order | Blocks |
| --- | ---: |
| ANP | 1,359 |
| APN | 1,355 |
| NAP | 1,406 |
| NPA | 1,368 |
| PAN | 1,342 |
| PNA | 1,362 |

The greatest absolute departure from 1/6 for butane was 0.004965
rounded up. The simultaneous radius was below 0.022746. Each paired
difference was zero with radius below 0.045491. All 24 intervals
were inside the specified margins. The joint power lower bound at
zero was 0.99975. Ten negative controls were rejected. Two of them
use nearly equal first-return counts and a biased second return.

An additional comparison across compounds found all four sequences
identical within every seed block. In the pin, the pure random branch
of ConformerGenerator initializes TorsionSetStrategyRandom with the
same seed. It draws a conformer index for each rigid fragment and
then a torsion index for each rotor, retrying a previously seen set.
With the same choice counts and acceptance pattern this can reproduce
the same order across compounds. These results provide no evidence
of independent draws across compounds or of physical populations.

Each of two preliminary and two final captures had 163,840 calls
and SHA-256
`00dd1254cd2ce59bbccddc1ab26f32e0fa3a570c22e84cb056782df407800180`.
The two final captures and the report with input digests remain in
reports/local. A different conformer strategy, more complex rotor
or a change to rigid fragment choice counts would require new checks.
