# Functional group counts, labels and score matching

Run `python3 scripts/project.py test-java` for
[FunctionalHierarchyTest](../validation/java/src/test/java/FunctionalHierarchyTest.java).
Use separate copies of the tests for the proposed behavior, as described in
[correction checks](correction-checks.md). The classification resources are
part of the pinned [ClassificationData](../upstream/openchemlib/src/main/java/com/actelion/research/chem/reaction/ClassificationData.java).
The group dictionary and the empirical score transform are upstream
definitions. Independent checks cover multiplicity, input reversal, tree
relationships and the best assignment under the stated weights.

## Occurrences and table boundaries

- Build disconnected methanols directly. Each component contributes one
  methyl alcohol. Check small counts through 127, then 128, 129, 255, 256
  and 257. The integer map agrees but the sorted count is narrowed to a
  signed byte. The failure sentinel is reached at 256. For functional-001,
  check the full integer through encode, decode and self-similarity. The
  existing four-bit count-width header cannot represent arbitrary counts.
  No extrapolation beyond the tested range or conversion of old data is
  claimed.
- Check reversed atom order, carbon-13, primary and secondary alcohols,
  disconnected mixtures and saturated hydrocarbons. Keep descriptor
  calculation and the sorted map checks separate.
- Walk 53 H, 27 D, 13 E, 14 C and 221 R entries. Check the order of the
  signed reaction deltas, both directional names where provided and the
  packed mask bytes. The first two RE'' masks specify 00000106 and
  00000601. Group zero refers to the low byte, independent of host order.

## Hierarchy and scoring

The leaf at 0357 is CH3-OH. Ethanol has group 0356 and the two share the
parent R-CH2-OH one step up. The dictionary reserves 1,024 slots for
leaves and 512 for the next level. The existing first offset of 1,024 for
level eight overlaps the next level at 1,536. The misplaced 00BE row among
level seven entries also masks the level eight boron label. The proposed
correction uses the corresponding offset for each level in both tables.
The supported levels tested here are zero through eight.

Functional-002 also addresses an inverted condition in the equivalence
search. The proposed rule is the first named common ancestor up to seven
steps above the leaves. Missing intermediate names do not end the search.
For example 004E and 004F meet at 004C after two steps. This interpretation
of sparse paths needs maintainer review. Equality is level zero. Test
symmetry and prefix bounds on all 523,776 distinct unordered pairs.
A separate sweep on the proposed table found 957 named leaves. Among
those there were 429,945 unrelated pairs and 428, 839, 1,393, 2,288,
6,751, 6,407 and 9,395 pairs at levels one to seven respectively.

The hierarchy-only experiment exposed collisions in the sorted match
set. A pair (i, j) and its reversal were treated as identical even though
the indices refer to different inputs. Only one occurrence of each group
is used in the bounded score panel. For each of three eight-symbol sets,
enumerate all 162 nonempty subsets of at most four elements and their
unordered pairs including self. Search all partial one-to-one assignments
in integer tenths. Apply the 0.7 transform once in double precision.
The 2e−6 absolute tolerance allows for float additions and normalization
of at most four matches. Require exact symmetry of the Java floats.

On these 39,609 pairs the hierarchy-only variant missed the optimum 228
times and was asymmetric 1,149 times. Matching remaining counts at each
level passed both checks on every pair. An earlier exploratory alphabet
included unnamed identifiers, with 204 and 1,380 discrepancies respectively.
The retained score panel uses named identifiers. The full descriptor
space, runtime for very large counts and application-specific score
thresholds remain unvalidated. These changes can alter similarity rankings
and are pending review. They do not change an accepted reference.
