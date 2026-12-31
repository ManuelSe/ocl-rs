# Replaying an MCS search when several starts tie

The [earlier propane observation](docking-engine.md) can be localized to
selection before pose optimization. These checks concern reproducibility
for a synthetic binding site. They measure neither binding affinity nor
whether a returned conformation is physically preferred.

## Setup

[DockTies](../validation/ensembles/DockTies.java) puts pentane in the
methane shell from DockingEngineTest with a three-carbon reference.
Use the explicit three reference positions, a fixed parser seed of 19,
three Monte Carlo steps, 12 Å padding, ChemPLP and one requested start.
The MCS multiplier permits three starting conformers. The positive
control requests three starts, giving all nine. Hash the original
coordinates for each role, preserve their order and check them again
after the call. Compare pose coordinates by SHA-256 of ordered
big-endian binary64 values. Retain each score separately.

[DockingEngine](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/docking/DockingEngine.java)
puts conformers and their core RMSDs into a HashMap. The stream sorts
only by the distance value. Conformer supplies a typed equality method
but inherits Object.hashCode. Encounter order for equal values need not
be stable. The seeded random stream does not specify it.

## Controlled experiments

[Collect](../scripts/dock_ties.py) each mode in a fresh JVM. Alternate
the number of unrelated identity hash requests before constructing each
engine. Internal capture uses copies compiled outside the source tree.
No generated class replaces the library in the raw mode.

* Run the unchanged search 20 times. Run 20 more recording the full
  aligned coordinates, RMSDs and selected indices. Instrumentation can
  affect which objects receive which hashes. Do not pair these runs by
  trial number.
* Keep the instrumentation but preserve insertion order in the map.
  Check all 20 searches against stable ascending distance order.
* Exercise all 84 subsets of size three in separate fresh engines by
  filtering before insertion. Use the same ordered map. Include the
  nine-start control. This deliberately tests counterfactual subsets
  even when some starts are ranked lower than others.

[Check](../scripts/analyze_ties.py) that every aligned array and RMSD
recurs identically in a build and assertion mode. Recover which start
produces which pose by intersecting all subsets returning each digest.
Each start belongs to 28 triples plus the full search. Require a bijection.
The pose with rank r, indexed from zero, must win exactly C(8−r, 2)
triples, since both other entries must rank below it. Recover the subset
from each returned pose sequence. Require its sorted distances to be the
three smallest and its scores to match the corresponding forced subset
exactly. A changed input, wrong selection, unseen pose, different score,
unstable ordered tie and out-of-range subset are negative controls.

## Observations

Each build used 145 searches with assertions and 145 without. Results
below apply to both modes. The range covers all choices consistent with
the exact distance ordering. No epsilon was used to declare a tie.

| Build | Admissible triples | Distinct raw / traced / ordered in 20 trials | Best score range |
|---|---:|---:|---:|
| Pin 8b796f0e | 84 | 18 / 16 / 1 | −15.852003 to −7.405924 |
| Upstream 46b34fc3 | 84 | 18 / 16 / 1 | −13.359252 to −9.202550 |
| Combined tree 45124585 | 2 | 2 / 2 / 1 | −14.221272 to −12.766392 |

The pin gives one core RMSD of 0.7357199119056722 Å for all nine.
In the combined tree the first two distances equal 0.028941808372402837 Å
and the next two equal 0.02894180837240286 Å. Only the latter pair
straddles the cutoff. Of 84 forced triples, 82 violate the observed ordering.
The largest within-pose score difference between forced subsets on the
pin was 5.33 × 10⁻¹⁵, with no coordinate differences. The other builds
gave zero within-pose differences. This distinction matters when a
global minimum is updated during start refinement.

These results establish a selection effect. They do not establish a
contract for resolving ties. No upstream defect was counted. Keep the
old fixed-geometry regression and avoid using a single exact top score
as a portable expectation for this fixture.

## Repeat

Run from the repository root with a matching source tree and built jar.
Use a fresh pair of output directories per build.

```bash
python3 scripts/test_analyze_ties.py
python3 scripts/dock_ties.py "$tree" "$jar" "$out/ea"
python3 scripts/dock_ties.py "$tree" "$jar" "$out/da" --disable
python3 scripts/analyze_ties.py "$out/ea" "$out/da"
```
