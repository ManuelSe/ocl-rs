# Self-organizing map persistence and scoring

The [training checks](som-training.md) are extended to persisted codebooks,
single-axis maps and a one-cell training control. The six SOM proposals
share one [implementation](../upstream/openchemlib/src/main/java/com/actelion/research/calc/SelfOrganizedMap.java).
The cursor and worker corrections concern training. Three additional
problems occur when scoring or training small maps.

## API coverage

[SomPersistenceTest](../validation/java/src/test/java/SomPersistenceTest.java)
uses handwritten files. The vector example has means (3, −2), legacy
variances (4, 16) and therefore standard deviations (2, 4). Four raw
queries are normalized in place, with a fresh copy supplied by the
controller each time. Each query must locate its own zero-distance
reference. The modern form must be written back in row order. A separate
four-row fixture repeats each coordinate twice, one standard deviation
above and below the mean. Using the sample denominator instead of the
population denominator fails the exact ±1 assertion.

The binary example places a different bit pair at the two ends of each
512-bit string. Each of the eight used positions has frequency 1/4.
A query containing both pairs from the first row shares two bits out
of four with either reference there. It shares none with the second
row. The expected Jaccard distances are 1/2 and 1. Both writers are
called directly and both readers through the base class. Unexpected
metadata tags must be rejected.

A scalar codebook isolates both base constructors and grid replacement.
After resizing from 2 × 3 to 3 × 2 all six slots must be empty. Distinct
integer values then expose transposed indices. An empty controller must
leave the loaded map intact. These tests add calls to ten declarations,
including four abstract methods whose implementations carry execution
counters. Dispatch through an abstract method cannot by itself establish
a hit on each possible implementation.

## Scoring observations

[SomScoring](../validation/differential/SomScoring.java) checks widths and
heights 1 through 5, three neighbourhood kernels, bounded and wrapped
topology, and both settings of the fast-match bit. Each cell is queried
twice on each of two codebook types. The panel has 10,800 queries on
600 grids per build. Reference positions are assigned in row order.

- A vector reference has one unit coordinate in 25 dimensions. Doubling
  it gives RMS distances 1/5 to the target and √5/5 to every other cell.
- A binary reference has a single set bit. Adding a bit absent from all
  references gives distances 1/2 to the target and 1 to every other cell.
- The score is the square root of dissimilarity. Equal neighbour
  distances cancel. At a clipped endpoint with one neighbour the inward
  shift is half the square root of the target-to-neighbour distance
  ratio. A singleton axis stays at zero. All exact matches stay at the
  grid point. The absolute tolerance of 1e−14 allows a few rounding
  steps in square roots and offsets on coordinates from zero to four.

| Build | Quick exceptions | Interpolation exceptions | One-cell reference after 16 steps |
| --- | ---: | ---: | ---: |
| Pin, release, parent, master, prior pool and prior integration separately | 10,800 | 348 | 11 |
| Only som-004 | 0 | 348 | 11 |
| Only som-005 | 10,800 | 0 | 11 |
| Only som-006 | 10,800 | 348 | 5 |
| Revised pool and revised integration separately | 0 | 0 | 0.0632565248929929 |

All full searches returned the independently selected cell.
[QuickAfterReadTest](../validation/java/src/test/java/QuickAfterReadTest.java)
covers **som-004**. The method comment explicitly includes assigning a
vector to a completed map. Fast mode 32 enables the training optimization.
It stores no previous match in the file. On reload a null history causes
a null dereference, and reusing a trained object can leave an old location
outside the new grid. The change clears stale positions and uses full
search when no start exists. A trained quick search with valid history is
still local. No global-optimum guarantee is assumed for that path.

[ThinMapTest](../validation/java/src/test/java/ThinMapTest.java) covers
**som-005**. With a 1 × 2 clipped map holding 0 and 4, a query of 1
should give (0, 0.5/√3) and score 1. Column 1 was read despite the
single column. Both axes are checked independently. There are 29
single-axis cells summed over shapes, including the 1 × 1 grid once.
Only the inexact query is affected. Six clipped modes and two reference
types give 348 failures. Wrapped and ordinary two-dimensional controls
remain unchanged.

## Training and reload

A separate panel trains 108 vector maps with both sides from 1 to 3,
the same 12 modes, fixed initial references starting at 11 and alternating
inputs −1, +1. Each map and its reloaded copy are queried. The pin gives
162 quick-search exceptions out of 216 calls, all 108 restored maps and
the 54 trained without fast matching. Both pre- and post-save calls
on the five clipped single-axis shapes give 60 interpolation exceptions.
Both counts fall to zero on the revised pool and integration.

[SingletonTrainingTest](../validation/java/src/test/java/SingletonTrainingTest.java)
covers **som-006**. The winner is the only cell. Dividing zero distance
by a zero diagonal leaves the weight undefined in every kernel. The
reference stays at its initial value 11. The proposed minimum diagonal of
one grid step leaves every larger grid unchanged. With 16 steps the
weight at step i is (16 − i)/32 for i from 0 to 15. The last weight
must be 1/32. The [reader](../scripts/som_scoring.py) computes the final
reference as an exact rational weighted sum. Each input contributes its
own weight times all subsequent retention factors. The initial value is
multiplied by all retention factors. A 1e−14 tolerance covers repeated
floating-point updates. Independently, the 1 × 2, 2 × 1 and 2 × 2
controls check the final weight for their own cycle counts.

The diagonal change alone leaves only the first update on this input.
The result 11 + (−1 − 11)/2 = 5 is a negative control. **The correction
requires som-002** to include the winner for the rest of training.
The revised pool gives the expected sum in all 12 modes.

## Reproduction and limitations

[Saved measurements](../reports/som-scoring.json) include per-mode values
and capture digests. The eleven labels below identify the source revisions.
The proposed changes and integrations are local. The pin is unchanged.

| Label | Revision |
| --- | --- |
| pin | 8b796f0e9 |
| release | fca222ead |
| cur | 4a80692d9 |
| master | 46b34fc38 |
| pool | 99696ad31 |
| combined | e0b0a8848 |
| fix4 | a75cf2470 |
| fix5 | bdb63bd1b |
| fix6 | fe651f10f |
| finalpool | 293126bb0 |
| finalunion | 4ae269e9b |

Use Java 21 and Bash. Set `jar` to the build and `label` to its label.
Run the first block once per build from the repository root.

```bash
out=reports/local/som
mkdir -p "$out"
javac -proc:none -cp "$jar" -d "$out" validation/differential/SomScoring.java
for cpu in 1 2
do
  for flag in ea da
  do
    timeout 90s java -XX:ActiveProcessorCount="$cpu" -Xmx512m \
      -XX:-OmitStackTraceInFastThrow "-$flag" -cp "$out:$jar" SomScoring \
      >"$out/$label-$cpu-$flag.tsv"
  done
done
```

```bash
python3 scripts/test_som_scoring.py
python3 scripts/som_scoring.py "$out" pin
python3 scripts/som_scoring.py "$out" finalpool finalunion
```

Supply all eleven labels for the complete report. The reader requires
byte-identical output across CPU and assertion settings. Exit 2 retains
the known differences, including the incomplete isolated correction.
Exit 0 is expected for the revised pool and integration. A malformed
capture or inconsistent results are errors. Reader controls check wrong
updates, duplicate modes, inconsistent counts and nonfinite weight records.

The training probes are deterministic. They do not evaluate stochastic
convergence, zero-variance data, empty fingerprints, arbitrary file
precision or concurrent access by unrelated callers. Reflection stops
only the executors owned by the tests, as the map exposes no shutdown
method. Public entry points and labels establish compatibility evidence.
Independent review remains open.
