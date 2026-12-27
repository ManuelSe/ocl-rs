# Conformer generator state and sampling

`GeneratorStateTest` covers the public torsion set, strategy, rule and
diagnostic APIs in `org.openmolecules.chem.conf.gen`. Four local proposals
await review. The repository observations use `PIN=true` and a separate
challenge uses the corrected expectations. All four findings reproduce on
`8b796f0e`, 2026.12.2 and `4a80692d`.

## Controls

The fixtures use explicit seeds for sampled coordinates and private or
disabled rigid fragment caches. Constructors using the default cache are
checked only for rigid initialization. The systematic butane strategy is
exhausted with both the three database torsions and six equally spaced 60°
choices. The sum of contributions must be one. For a two-state fragment
with weights 3/4 and 1/4, an 80-point midpoint grid selects the first
state 60, 50 and 40 times at progress 0, 1/2 and 1. This tests the documented
transition to a uniform distribution without statistical uncertainty.

Returned conformers are linked to diagnostic rows by name. The test checks
atom counts, likelihood, bond torsions, rigid fragment indexes, trial and
success counts, limit reporting and stored collision information. Short
two-bit keys, directional rule coverage, copying without collision strain
and stored strain ordering are separate controls.

## conformergen-001 · Torsion set encoding

A C20 chain with three settings per rotor has 17 two-bit fields. Changing
only field 0 or only field 16 must produce different keys. Java masks an
int shift distance modulo 32 before the result is widened. The two states
therefore compare equal. On C37 only 17 of 34 single changes remain distinct.

`TorsionSetEncoder` must also reserve the first field after each 64-bit
boundary. Otherwise the next field occupies the same position. The proposed
patch widens before shifting for torsions, fragment indexes and rules, counts
the first field of a new word, uses unsigned extraction for diagnostics, and
skips zero-width fields in mask queries. Tests exercise the field at bit 62,
a rule targeting bit 32, a fixed fragment following exactly 64 bits, and
66 binary rigid fragment choices. Keys are compared within the same
encoding layout. No cross-layout equality contract is assumed.

## conformergen-002 · Reuse across molecules

`ConformerGenerator.initialize` returns early when there are no rotors. The
strategy from butane remains visible on ethane, which then reports three
potential conformers. A fresh instance reports one. The earlier diagnostics,
fragment array and base conformer map also remain reachable. Returning to
pentane with diagnostic mode disabled exposes the old diagnostic object.

A separate control starts with `CC(C)(C)CC(C)(C)C`, seed 123, private cache,
systematic strategy, and a one-trial limit. The search returns null after
collisions. The retained completion flag then blocks a new butane run. The
proposal resets all five fields with the per-molecule counters. Both runs
use the same generator options. Random state, timeouts, cache policy and
the first run's fallback behavior are unchanged.

## conformergen-003 · Learned collision rules

The documented contract of `getNextTorsionSet` uses reported fragment
collisions to avoid incompatible trials. The selector currently sums the
new candidate's own collision strain once for each matching rule. A new
candidate has zero measured strain. The proposal uses the existing mask
comparison to sum the matching rule intensities. The public
`getCollisionStrainIfMatches` continues returning the candidate's measured
strain. Filtering at the trial limit now reports the actual budget in the
previously unreachable diagnostic branch.

A controlled pentane example supplies a lower-triangular fragment collision
matrix for pair (2, 1). This is a report to the strategy API, independent of
the physical collision energy of pentane. The initial tolerance is 6.
Strain 4 leaves the next proposal available, while 6 and 7 should exclude
the repeated torsion. Two matching intensities of 3.5 also exceed the
threshold. For a real systematic hexane search using 60° steps, seed 123
and 80 trials, the same 32 index sets are returned in order. The number of
built conformers drops from 80 to 70.

### Sampling effects

An extra pin comparison used seeds 123 and 20261219, all four strategies,
one fresh private cache per seed and panel, optimization off, diagnostics on.
The 40-trial database panel used C4 through C9, the three branched alkanes
`CC(C)(C)CC(C)(C)C`, `CC(C)(C)CCC(C)(C)C`, `CC(C)(C)CCCC(C)(C)C`,
and `CCOC(=O)CCO`, `OCCNCCO`, `c1ccccc1CCCCc1ccccc1`. The 80-trial 60°
panel used C6 through C9 and the three branched alkanes. Searches were
bounded by the trial limit and checked for unique returned index sets and
finite coordinates.

All 96 database runs retained the same ordered index sets, counts and exit
messages. On the 60° grid, 29 of 56 runs built fewer candidates, 147 fewer
in total. Six adaptive random searches changed their returned sets. For
example the C6 run at seed 123 returned 36 instead of 39. The adaptive
strategy uses measured collisions to choose later trials, and a filtered
trial has no measured geometry. No claim of identical sampling or improved
physical quality follows. The isolated 003 and combined proposals gave
identical results on these recorded checks.

## conformergen-004 · Saturating the permutation count

`TorsionSetStrategy` multiplies all torsion and fragment counts in an int,
using `Integer.MAX_VALUE` if the final result is nonpositive. Positive
wraparound escapes this check. For C24 the true product 3²¹ is
10,460,353,203. The reported count is 1,870,418,611. The proposed policy
extends the existing saturation convention to every positive product above
the int range. Each pair of factors fits a long because the previous value
was already capped. A BigInteger oracle checks exponents 19, 20, 21 and 41
for the database choices and 10 and 13 for 60° steps. Only initialization
is needed. These products count possible settings before collisions.

## Checks

Tests were compiled with `javac -proc:none` against the pin and JUnit.
Standalone Java examples and isolated classes were built with
`javac --release 8`. The affected Java sources match across all three builds.
The command `java -ea -jar junit.jar execute --class-path <classes:jar> --select-class GeneratorStateTest`
was run twice on the pin and once each on the release and comparison
snapshot. All ten observations passed with no skips. Corrected expectations
failed in exactly four methods on every unchanged parent, three on each
isolated overlay (the remaining findings), and zero on the combined overlay.
Each example showed its expected change both separately and together.
All eight existing `EnsembleTest` and `PopulationAuditTest` methods passed on
the pin, every isolated patch and the combined overlay.
