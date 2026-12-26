# Connectivity, paths and fragment traversal

Run `python3 scripts/project.py test-java` after setup. The eight tests in
[TraversalAuditTest](../validation/java/src/test/java/TraversalAuditTest.java)
use [ExtendedMolecule at the pin](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/ExtendedMolecule.java#L811-L1410)
via StereoMolecule. The carbon fixtures enumerate labelled simple graphs,
including disconnected and highly strained examples. They test connectivity
without a claim about stability or synthesis.

## Independent checks

The edge table comes from the input bits. Floyd–Warshall computes all distances
with forbidden bonds removed and forbidden atoms barred as intermediates.
No OCL path, ring or component calculation supplies the expected results.

* Across 1,099 graphs with one to five atoms, compare `shareSameFragment`,
  both `getPathLength` overloads, exact and insufficient distance limits and
  `getAverageTopologicalAtomDistance`. Average over other reachable atoms.
  NaN for a singleton is a Java observation.
* For four atoms, vary every bond among absent, allowed and forbidden,
  then vary all atom masks. The 186,624 ordered endpoint cases include
  masked endpoints as allowed by `getPath`. Check both overloads, including
  separate short-mask examples. Validate each shortest route against the
  input table and `getPathBonds` without requiring any particular tie break.
* Across 32,768 graph and marker combinations, compare marked-only
  `getFragmentNumbers` with the induced graph, numbering by first atom.
  Check that each marker survives repeated changes.
* Remove each oriented attachment edge in all four-atom graphs. Among 384
  cases, an alternate route implies a ring and hence −1 for both
  `getSubstituentSize` and `getSubstituent`. Otherwise check the remaining
  component, membership, wildcard and destination mapping.
* For each of 256 graph and root combinations compare all three
  `getFragmentAtoms` overloads, including null masks, and check `addFragment`
  with an existing destination atom, source map numbers and breadth-first
  depth order. Additional cases cover metal traversal and explicit hydrogen.
  A short output array covers only represented atoms. All tested roots have
  a slot in the array.

## Discrepancies under review

**graph-003.** For N and Fe connected only by a metal-ligand bond, neither
atom is reached from the other by default. Reversing the stored bond
endpoints should preserve the copy. Instead, when the root is stored first,
the bond is copied using an unassigned map entry for the other end. A
default zero gives a self-loop or links to an existing atom. A map filled
with −1 gives an invalid endpoint. Checking both ends before copying
preserves a zero-order bond within the selected set. The test crosses two
roots, two orientations, three map or destination choices and seven helper
settings from no precomputation to stereotopic symmetry.

**graph-004.** With CC.O the same call for atom 0 twice returns 2 then 1.
Selecting oxygen next leaves all three flags set. The count includes the
root but skips marked neighbours, so it measures neither total size nor
newly added atoms. The [original overload](https://github.com/Actelion/openchemlib/commit/fe1988bb9d5d822052b0a23194802db163d1030d)
documents a result array and a fragment size. The adjacent overload and
[DataWarrior's extraction task](https://github.com/thsa/datawarrior/blob/00712c1d70269fed86f233e3a28ca2461dced873/src/com/actelion/research/datawarrior/task/chem/DETaskExtractUnconnectedFragment.java#L278-L282)
supply fresh arrays. No use requiring accumulation was found in the callers
checked. The analogous `getSubstituent` clears its output. Clearing just the
represented molecule slots gives 2 both times, then only oxygen marked,
and preserves spare capacity. This also handles a change in metal traversal
mode. External callers relying on undocumented accumulation or premarked
barriers would see a change.

## Experiments

On 8b796f0e and 4a80692d, the unmodified observation suite passed 8/8.
In a scratch copy of the test, switch `PIN` to false to require both
corrections. With JUnit and the matching jar, place the isolated
`ExtendedMolecule` class compiled with `javac --release 8` before that jar.
The corrected assertions passed 6/8 before changes, 7/8 with either
correction alone and 8/8 together on each revision. The two PR examples
also reproduced independently and passed with their respective changes.

Three separate temporary mutations to the unmodified Java class each
failed exactly one observation test on each revision. Ignoring the bond
mask failed `simultaneousExclusions`, accepting unmarked intermediates
failed `markedFragments`, and adding one to the mean denominator failed
`shortestPaths`. No mutation or upstream source change is part of the suite.

## Independent checks of the proposed changes

For a star containing N, O, H and Fe, all atom orders and edge orientations
were checked at three helper levels. Roots were selected after helper
preparation since hydrogen handling can move indices. A nonempty destination
and a map filled with −1 exposed 1,152 incorrect copies in 2,304 trials.
Checking both endpoints removed all 1,152. In 248,832 flag comparisons
with both metal modes, 214,272 mismatches were reduced to zero by resetting
the represented slots. Neither change required the other.

For carbon with one to four explicit H atoms and varying D substitution,
2,682 represented roots returned the size of the represented fragment.
For 924 roots beyond the supplied array the original exception was preserved.
The proposed reset checks the root first to keep the output intact in this
case. The Javadoc does not settle how a missing hydrogen slot should be
counted. No new count convention is assumed.
